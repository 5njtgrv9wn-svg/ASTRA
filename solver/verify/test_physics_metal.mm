// Runs eval_case (physics_cases.h) on the GPU, compiled at run time, and compares it with
// C++ float and C++ double on the same inputs. Then solves many implicit lines at once and
// checks that the result does not depend on how many threads run together (see the warning
// in physics/blocktri.h).
// Usage: test_physics_metal <solver directory>
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <cstdio>
#include <vector>
#include "physics_inputs.h"

static int failures = 0;

// The Metal run-time compiler gets one string, so local includes are resolved here.
static NSString* load(NSString* root) {
  NSArray* files = @[ @"physics/types.h", @"physics/blocktri.h", @"physics/flux.h", @"physics/reconstruct.h",
                      @"physics/schemes.h", @"physics/viscous.h", @"physics/sst.h", @"physics/sa.h", @"verify/physics_cases.h" ];
  NSMutableString* all = [NSMutableString string];
  for (NSString* f in files) {
    NSString* s = [NSString stringWithContentsOfFile:[root stringByAppendingPathComponent:f]
                                            encoding:NSUTF8StringEncoding error:nil];
    if (!s) { fprintf(stderr, "cannot read %s/%s\n", root.UTF8String, f.UTF8String); exit(2); }
    for (NSString* line in [s componentsSeparatedByString:@"\n"])
      if (![line hasPrefix:@"#include \""] && ![line hasPrefix:@"#pragma once"]) [all appendFormat:@"%@\n", line];
  }
  [all appendString:@"kernel void run(device const CaseIn<float>* in [[buffer(0)]], device CaseOut<float>* out [[buffer(1)]],\n"
                     "                uint i [[thread_position_in_grid]]) { CaseIn<float> c = in[i]; out[i] = eval_case(c); }\n"
                     "kernel void line(device const CaseIn<float>* in [[buffer(0)]], device BtRow<float>* rows [[buffer(1)]],\n"
                     "                 device Vec5<float>* x [[buffer(2)]], constant int& nj [[buffer(3)]], uint l [[thread_position_in_grid]]) {\n"
                     "  device const CaseIn<float>* c = in + l * nj;\n"
                     "  BtRow<float> prev = bt_start<float>();\n"
                     "  for (int j = 0; j < nj; j++) {\n"
                     "    LineRow<float> r = line_row(Prim<float>(c[j > 0 ? j - 1 : 0].L), CaseIn<float>(c[j]), Prim<float>(c[j + 1 < nj ? j + 1 : j].L));\n"
                     "    prev = bt_forward(r.lo, r.di, r.up, r.b, prev);\n"
                     "    rows[l * nj + j] = prev;\n"
                     "  }\n"
                     "  Vec5<float> y; for (int k = 0; k < 5; k++) y.a[k] = 0.0f;\n"
                     "  for (int j = nj - 1; j >= 0; j--) { y = bt_backward(BtRow<float>(rows[l * nj + j]), y); x[l * nj + j] = y; }\n"
                     "}\n"];
  return all;
}

struct Stat { const char* name; double tol, gpu = 0, cpu = 0, gc = 0; };
static void worst(double& w, double e) { if (!(e <= w)) w = e; }

// Compares count values of one group; scale is the size of the terms that make up the group.
template <class A, class B>
static void group(Stat& s, const A& gpu, const A& cpu, const B& ref, double scale) {
  static_assert(sizeof(A) % 4 == 0 && sizeof(B) == 2 * sizeof(A));
  const float *g = (const float*)&gpu, *c = (const float*)&cpu;
  const double* r = (const double*)&ref;
  for (size_t i = 0; i < sizeof(A) / 4; i++) {
    worst(s.gpu, std::fabs(g[i] - r[i]) / scale);
    worst(s.cpu, std::fabs(c[i] - r[i]) / scale);
    worst(s.gc, std::fabs(double(g[i]) - double(c[i])) / scale);
  }
}
template <class A> static double biggest(const A& a) {
  const double* p = (const double*)&a;
  double m = 0;
  for (size_t i = 0; i < sizeof(A) / 8; i++) m = std::fmax(m, std::fabs(p[i]));
  return m;
}
template <class V> static void rel(Stat& s, V gpu, V cpu, double ref) {
  double d = std::fabs(ref);
  group(s, gpu, cpu, ref, d > 0 ? d : 1);
}

// Backward error, in double, of the solves of one case, with that device's own matrices.
static double solve_error(const CaseOut<float>& o) {
  auto D = [](const Mat5<float>& m, double s) {
    Mat5<double> r;
    for (int i = 0; i < 25; i++) r.a[i / 5][i % 5] = s * m.a[i / 5][i % 5];
    return r;
  };
  auto V = [](const Vec5<float>& v) { Vec5<double> r; for (int i = 0; i < 5; i++) r.a[i] = v.a[i]; return r; };
  Mat5<double> hj = D(o.jac, 0.5), hm = D(o.absm, 0.5);
  Mat5<double> di = mat5_axpy(mat5_axpy(D(o.cons, 4 * double(o.rad)), 1.0, hm), 1.0, hj);
  Mat5<double> up = mat5_axpy(hj, -1.0, hm), lo = mat5_axpy(mat5_scale(hj, -1.0), -1.0, hm);
  double b[5] = {o.phys.c0, o.phys.mx, o.phys.my, o.phys.mz, o.phys.e}, e = 0, bm = 0;
  for (double x : b) bm = std::fmax(bm, std::fabs(x));
  Vec5<double> x = V(o.sol), a = V(o.line0), c = V(o.line1);
  Vec5<double> r0 = mat5_vec(di, x), r1 = mat5_vec(di, a), r2 = mat5_vec(up, c), r3 = mat5_vec(lo, a), r4 = mat5_vec(di, c);
  double s1 = biggest(di) * biggest(x) + bm, s2 = biggest(di) * std::fmax(biggest(a), biggest(c)) + bm;
  for (int i = 0; i < 5; i++) {
    worst(e, std::fabs(r0.a[i] - b[i]) / s1);
    worst(e, std::fabs(r1.a[i] + r2.a[i] - b[i]) / s2);
    worst(e, std::fabs(r3.a[i] + r4.a[i] - b[i]) / s2);
  }
  return e;
}

static void test_lines(id<MTLDevice> dev, id<MTLCommandQueue> queue, id<MTLLibrary> lib) {
  const int NL = 16384, NJ = 32, NT = NL * NJ, REPEATS = 20;
  NSError* err = nil;
  id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"line"] error:&err];
  if (!pso) { fprintf(stderr, "%s\n", err.localizedDescription.UTF8String); exit(2); }
  id<MTLBuffer> bi = [dev newBufferWithLength:NT * sizeof(CaseIn<float>) options:MTLResourceStorageModeShared];
  id<MTLBuffer> br = [dev newBufferWithLength:NT * sizeof(BtRow<float>) options:MTLResourceStorageModeShared];
  id<MTLBuffer> bx = [dev newBufferWithLength:NT * sizeof(Vec5<float>) options:MTLResourceStorageModeShared];
  CaseIn<float>* in = (CaseIn<float>*)bi.contents;
  Rng r(78);
  for (int i = 0; i < NT; i++) in[i] = cast<float>(rand_case(r, (i / NJ) & 1));
  auto run = [&](int first, int count) {
    int nj = NJ;
    size_t c = size_t(first) * NJ;
    id<MTLCommandBuffer> cb = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:pso];
    [enc setBuffer:bi offset:c * sizeof(CaseIn<float>) atIndex:0];
    [enc setBuffer:br offset:c * sizeof(BtRow<float>) atIndex:1];
    [enc setBuffer:bx offset:c * sizeof(Vec5<float>) atIndex:2];
    [enc setBytes:&nj length:sizeof nj atIndex:3];
    [enc dispatchThreads:MTLSizeMake(count, 1, 1) threadsPerThreadgroup:MTLSizeMake(32, 1, 1)];
    [enc endEncoding];
    [cb commit];
    [cb waitUntilCompleted];
    if (cb.error) { fprintf(stderr, "%s\n", cb.error.localizedDescription.UTF8String); exit(2); }
  };
  const Vec5<float>* x = (const Vec5<float>*)bx.contents;
  for (int l = 0; l < NL; l += 32) run(l, 32);
  std::vector<Vec5<float>> serial(x, x + NT);
  // CPU, float, for every 16th pair of lines.
  double e = 0;
  std::vector<BtRow<float>> rows(NJ);
  for (int l = 0; l < NL; l += (l & 1) ? 31 : 1) {
    const CaseIn<float>* c = in + size_t(l) * NJ;
    BtRow<float> prev = bt_start<float>();
    for (int j = 0; j < NJ; j++) {
      LineRow<float> q = line_row(c[std::max(j - 1, 0)].L, c[j], c[std::min(j + 1, NJ - 1)].L);
      rows[j] = prev = bt_forward(q.lo, q.di, q.up, q.b, prev);
    }
    Vec5<float> y{};
    double big = 0, d = 0;
    for (int j = NJ - 1; j >= 0; j--) {
      y = bt_backward(rows[j], y);
      for (int k = 0; k < 5; k++) {
        big = std::fmax(big, std::fabs(y.a[k]));
        worst(d, std::fabs(double(y.a[k]) - serial[size_t(l) * NJ + j].a[k]));
      }
    }
    worst(e, d / big);
  }
  bool ok = e <= 1e-3;
  failures += !ok;
  printf("%-4s implicit lines, 32 at a time: GPU - CPU float, relative %.2e  limit 1e-03\n", ok ? "ok" : "FAIL", e);
  long wrong = 0;
  for (int t = 0; t < REPEATS; t++) {
    memset(bx.contents, 0xff, bx.length);
    run(0, NL);
    for (int i = 0; i < NT; i++) wrong += memcmp(&x[i], &serial[i], sizeof x[i]) != 0;
  }
  failures += wrong != 0;
  printf("%-4s implicit lines, %d at once, %d times: cells that differ from 32 at a time: %ld of %ld\n", wrong ? "FAIL" : "ok", NL, REPEATS,
         wrong, long(NT) * REPEATS);
}

int main(int argc, char** argv) {
  @autoreleasepool {
    NSString* src = load([NSString stringWithUTF8String:argc > 1 ? argv[1] : "."]);
    const int N = 16384;
    std::vector<CaseIn<double>> ind(N);
    Rng r(77);
    for (int i = 0; i < N; i++) {
      CaseIn<double>& c = ind[i];
      c = rand_case(r, i & 1);
      if (i % 16 == 2 || i % 16 == 3) c.R = c.L;
      if (i % 16 == 4 || i % 16 == 5) c.L.k = 0;
      if (i % 16 == 6 || i % 16 == 7) { c.d = i % 32 < 16 ? 1e-8 : 100; c.g = {}; }
    }
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    if (!dev) { fprintf(stderr, "no Metal device\n"); return 2; }
    id<MTLCommandQueue> queue = [dev newCommandQueue];
    id<MTLBuffer> bi = [dev newBufferWithLength:N * sizeof(CaseIn<float>) options:MTLResourceStorageModeShared];
    id<MTLBuffer> bo = [dev newBufferWithLength:N * sizeof(CaseOut<float>) options:MTLResourceStorageModeShared];
    CaseIn<float>* in = (CaseIn<float>*)bi.contents;
    for (int i = 0; i < N; i++) in[i] = cast<float>(ind[i]);
    for (int fast = 0; fast < 2; fast++) {
      MTLCompileOptions* opt = [MTLCompileOptions new];
      opt.mathMode = fast ? MTLMathModeFast : MTLMathModeSafe;
      NSError* err = nil;
      id<MTLLibrary> lib = [dev newLibraryWithSource:src options:opt error:&err];
      if (!lib) { fprintf(stderr, "%s\n", err.localizedDescription.UTF8String); return 2; }
      if (err) printf("compiler: %s\n", err.localizedDescription.UTF8String);
      id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"run"] error:&err];
      if (!pso) { fprintf(stderr, "%s\n", err.localizedDescription.UTF8String); return 2; }
      memset(bo.contents, 0xff, bo.length);  // NaN, so results that were not written fail
      id<MTLCommandBuffer> cb = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
      [enc setComputePipelineState:pso];
      [enc setBuffer:bi offset:0 atIndex:0];
      [enc setBuffer:bo offset:0 atIndex:1];
      [enc dispatchThreads:MTLSizeMake(N, 1, 1) threadsPerThreadgroup:MTLSizeMake(pso.threadExecutionWidth, 1, 1)];
      [enc endEncoding];
      [cb commit];
      [cb waitUntilCompleted];
      if (cb.error) { fprintf(stderr, "%s\n", cb.error.localizedDescription.UTF8String); return 2; }
      const CaseOut<float>* out = (const CaseOut<float>*)bo.contents;

      Stat conv{"physical_flux, roe_flux", 5e-6}, jac{"flux_jacobian, roe_abs_matrix", 5e-6}, con{"cons_from_prim", 5e-6},
          vis{"viscous_flux", 5e-6}, vj{"viscous_jacobian_thin", 5e-6}, sc{"temperature, viscosity, radius, omega_wall", 5e-6},
          mu{"muscl", 5e-6}, F{"SST F1, F2", 2e-5}, pt{"SST mut, sig, beta, gamma, cross", 2e-5}, so{"SST sources, diagonals", 2e-5},
          tf{"SST advective, diffusive flux", 2e-5}, sol{"5x5 solve, two-cell line (backward error)", 1e-5};
      int sing = 0;
      for (int i = 0; i < N; i++) {
        const CaseIn<double>& c = ind[i];
        const CaseOut<float>& g = out[i];
        CaseOut<float> f = eval_case(in[i]);
        CaseOut<double> d = eval_case(c);
        double a20 = 20 * c.area, rho = c.P.incompressible ? 1 : c.L.rho;
        group(conv, g.phys, f.phys, d.phys, a20);
        group(conv, g.roe, f.roe, d.roe, a20);
        group(jac, g.jac, f.jac, d.jac, a20);
        group(jac, g.absm, f.absm, d.absm, a20);
        group(con, g.cons, f.cons, d.cons, 1);
        double gm = std::fmax(std::fmax(biggest(c.g.u), biggest(c.g.v)), std::fmax(biggest(c.g.w), biggest(c.g.t)));
        group(vis, g.visc, f.visc, d.visc, gm > 0 ? 10 * (c.mu + c.mut) * gm * c.area : 1);
        group(vj, g.vjac, f.vjac, d.vjac, biggest(d.vjac));
        rel(sc, g.temp, f.temp, d.temp);
        rel(sc, g.visco, f.visco, d.visco);
        rel(sc, g.rad, f.rad, d.rad);
        rel(sc, g.omw, f.omw, d.omw);
        group(mu, g.mu_left, f.mu_left, d.mu_left, 1);
        group(mu, g.mu_right, f.mu_right, d.mu_right, 1);
        group(F, g.sst.F1, f.sst.F1, d.sst.F1, 1);
        group(F, g.sst.F2, f.sst.F2, d.sst.F2, 1);
        rel(pt, g.sst.mut, f.sst.mut, d.sst.mut);
        rel(pt, g.sst.sigk, f.sst.sigk, d.sst.sigk);
        rel(pt, g.sst.sigw, f.sst.sigw, d.sst.sigw);
        rel(pt, g.sst.beta, f.sst.beta, d.sst.beta);
        rel(pt, g.sst.gamma, f.sst.gamma, d.sst.gamma);
        double w = c.L.om, s2 = c.P.sst_vorticity ? vorticity2(c.g) : strain2(c.g);
        double crs = 2 * rho * 0.856 / w * (std::fabs(c.g.k.x * c.g.om.x) + std::fabs(c.g.k.y * c.g.om.y) + std::fabs(c.g.k.z * c.g.om.z));
        double dk = 0.09 * rho * w * c.L.k, dw = d.sst.beta * rho * w * w;
        group(pt, g.sst.cross, f.sst.cross, d.sst.cross, crs > 0 ? crs : 1);
        group(so, g.src.sk, f.src.sk, d.src.sk, dk > 0 ? std::fabs(d.src.sk) + 2 * dk : 1);
        group(so, g.src.som, f.src.som, d.src.som, d.sst.gamma * rho * s2 + dw + crs);
        rel(so, g.src.dk, f.src.dk, d.src.dk);
        rel(so, g.src.dom, f.src.dom, d.src.dom);
        group(tf, g.adv.k, f.adv.k, d.adv.k, 4 * c.area * (c.L.k + c.R.k));
        group(tf, g.adv.om, f.adv.om, d.adv.om, 4 * c.area * (w + c.R.om));
        double tk = (c.mu + d.sst.mut) * c.area * biggest(c.g.k), tw = (c.mu + d.sst.mut) * c.area * biggest(c.g.om);
        group(tf, g.dif.k, f.dif.k, d.dif.k, tk > 0 ? tk : 1);
        group(tf, g.dif.om, f.dif.om, d.dif.om, tw > 0 ? tw : 1);
        worst(sol.gpu, solve_error(g));
        worst(sol.cpu, solve_error(f));
        sing += g.singular != 0;
      }
      printf("%s, %s math, %d cases, GPU time %.2f ms. Largest errors:\n", dev.name.UTF8String, fast ? "fast" : "safe", N,
             1e3 * (cb.GPUEndTime - cb.GPUStartTime));
      printf("     %-46s %10s %10s %10s  limit\n", "", "GPU-double", "CPU-double", "GPU-CPU");
      for (const Stat& s : {conv, jac, con, vis, vj, sc, mu, F, pt, so, tf, sol}) {
        bool ok = s.gpu <= s.tol && s.gc <= s.tol && s.cpu <= s.tol;
        failures += !ok;
        char gc[16] = "         -";  // backward errors are not a difference between devices
        if (s.name != sol.name) snprintf(gc, sizeof gc, "%10.2e", s.gc);
        printf("%-4s %-46s %10.2e %10.2e %s  %.0e\n", ok ? "ok" : "FAIL", s.name, s.gpu, s.cpu, gc, s.tol);
      }
      failures += sing != 0;
      printf("%-4s false singular flags: %d\n", sing ? "FAIL" : "ok", sing);
      test_lines(dev, queue, lib);
    }
  }
  printf("test_physics_metal: %d failure(s)\n", failures);
  return failures != 0;
}
