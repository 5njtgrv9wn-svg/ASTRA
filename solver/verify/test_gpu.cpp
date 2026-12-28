// GPU loops against the CPU loops of Solver<float>, with Solver<double> as the judge of what rounding explains.
// 1. each stage from the same state; 2. 50 iterations side by side; 3. repeated full-size dispatches, bit by bit,
// against 32 threads at a time (see the warning in physics/blocktri.h).
#include <sys/stat.h>
#include <cstdio>
#include <cstring>
#include "../metal/gpu.h"
#include "../metal/shared.h"
#include "gpu_meshes.h"

static int failures = 0;
static void line(bool ok, const char* what, const std::string& text) {
  failures += !ok;
  printf("%-4s %-34s %s\n", ok ? "ok" : "FAIL", what, text.c_str());
}
static std::string fmt(const char* f, double a, double b, double c) { char t[200]; snprintf(t, sizeof t, f, a, b, c); return t; }

struct Mesh { std::string name; Grid g; Metrics m; Case c; };

// Relative L2 difference, worst field. Values are get(field, cell).
struct Diff { double gpu = 0, cpu = 0; };
template <class A, class B, class C> Diff compare(const std::vector<size_t>& cells, int fields, A gpu, B cpu, C dbl) {
  Diff o;
  for (int f = 0; f < fields; f++) {
    double g = 0, c = 0, n = 0;
    for (size_t i : cells) {
      double d = dbl(f, i), x = double(gpu(f, i)) - d, y = double(cpu(f, i)) - d;
      g += x * x; c += y * y; n += d * d;
    }
    if (n == 0) n = 1;
    double rg = std::sqrt(g / n), rc = std::sqrt(c / n);
    if (!(rg <= o.gpu)) o.gpu = rg;
    if (!(rc <= o.cpu)) o.cpu = rc;
  }
  return o;
}
static void judge(const char* what, Diff d) {
  line(d.gpu <= 3 * d.cpu + 2e-6, what, fmt("GPU - double %.2e   CPU float - double %.2e", d.gpu, d.cpu, 0));
}
template <class V> static double part(const V& v, int f) { return double(reinterpret_cast<const std::decay_t<decltype(v.a[0])>*>(&v)[f]); }

static void test_stages(const Mesh& M, bool fast) {
  Setup su = make_setup(M.c, M.g);
  Solver<float> F(M.c, M.g, M.m, su);
  Solver<double> D(M.c, M.g, M.m, su);
  // A state with a developing boundary layer.
  wavy_state(F, 0.05);
  for (int n = 0; n < 10; n++) { F.residual(); F.advance(5); }
  for (size_t v = 0; v < 7; v++) for (size_t c = 0; c < F.q[v].size(); c++) D.q[v][c] = double(F.q[v][c]);
  F.set_vortex(0.3); D.set_vortex(0.3);
  GpuSolver G(F, fast);
  size_t N = size_t(M.g.total);
  std::vector<size_t> in, faces[3], near;               // interior, faces of each direction, interior + first ghosts
  for (auto& B : M.g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) in.push_back(size_t(B.cell(i, j, k)));
  for (int e = 0; e < F.ndir; e++) for (auto& B : M.g.blocks)
    for (int k = 0; k < B.nk + (e == 2); k++) for (int j = 0; j < B.nj + (e == 1); j++) for (int i = 0; i < B.ni + (e == 0); i++) faces[e].push_back(size_t(B.cell(i, j, k)));
  near = in;
  for (auto& b : M.g.bfaces) near.push_back(size_t(b.cell - b.inward));
  std::vector<size_t> both = near;
  for (auto& b : M.g.bfaces) both.push_back(size_t(b.cell - 2 * b.inward));
  for (int i : M.g.ghost_dst) both.push_back(size_t(i));

  printf("--- %s: %ld cells, %zu blocks, %s, %s math\n", M.name.c_str(), M.g.interior, M.g.blocks.size(),
         M.c.incompressible ? "incompressible" : "compressible", fast ? "fast" : "safe");
  auto go = [&](const char* s) { G.stage(s, 20); G.commit(); G.wait(); };
  auto soa = [&](const char* n) { const float* p = G.data(n); return [p, N](int f, size_t c) { return p[size_t(f) * N + c]; }; };
  auto aos = [&](const char* n, size_t w) { const float* p = G.data(n); return [p, w](int f, size_t c) { return p[c * w + size_t(f)]; }; };

  F.fill_ghosts(); D.fill_ghosts(); go("fill_ghosts");
  judge("fill_ghosts", compare(both, 7, soa("q"), [&](int f, size_t c) { return F.q[f][c]; }, [&](int f, size_t c) { return D.q[f][c]; }));
  F.gradients(); D.gradients(); F.turbulence_points(); D.turbulence_points(); go("gradients");
  auto grad = [](auto& s) { return [&s](int f, size_t c) { return reinterpret_cast<decltype(&s.vol[0])>(&s.grad[c])[f]; }; };
  judge("gradients", compare(near, 18, aos("grad", 18), grad(F), grad(D)));
  auto tv = [](auto& s) { return [&s](int f, size_t c) { return f == 0 ? s.mut[c] : f == 1 ? s.tp[c].sigk : f == 2 ? s.tp[c].sigw : f == 3 ? s.src[c].dk : s.src[c].dom; }; };
  judge("turbulence_points", compare(near, 3, soa("tv"), tv(F), tv(D)));
  judge("destruction terms", compare(in, 5, soa("tv"), tv(F), tv(D)));
  F.residual(); D.residual(); go("fluxes");
  auto res = [](auto& s) { return [&s](int f, size_t c) { return f < 5 ? reinterpret_cast<decltype(&s.vol[0])>(&s.res[c])[f] / s.vol[c] : f == 5 ? s.rest[c].k / s.vol[c] : s.rest[c].om / s.vol[c]; }; };
  auto gres = [r = G.data("res"), &F](int f, size_t c) { return r[7 * c + size_t(f)] / F.vol[c]; };
  judge("residual / volume", compare(in, 7, gres, res(F), res(D)));
  Diff md;
  for (int e = 0; e < F.ndir; e++) {
    Diff x = compare(faces[e], 1, [p = G.data("md") + size_t(e) * N](int, size_t c) { return p[c]; }, [&](int, size_t c) { return F.md[e][c]; }, [&](int, size_t c) { return D.md[e][c]; });
    md.gpu = std::max(md.gpu, x.gpu); md.cpu = std::max(md.cpu, x.cpu);
  }
  judge("mass fluxes", md);
  {
    go("norms");
    Norms a = G.norms(), b = F.norms();
    double w = 0; for (int v = 0; v < 5; v++) if (b.r[v] > 0) w = std::max(w, std::fabs(a.r[v] / b.r[v] - 1));
    line(w < 1e-3, "norms", fmt("largest relative difference to the CPU %.2e", w, 0, 0));
  }
  F.time_step(20); D.time_step(20); go("time_step");
  judge("time_step", compare(in, 1, soa("vdt"), [&](int, size_t c) { return F.vdt[c]; }, [&](int, size_t c) { return D.vdt[c]; }));
  F.jacobians(); D.jacobians(); go("jacobians");
  auto diag = [](auto& s) {                              // the diagonal block as factor_lines builds it
    using T = std::decay_t<decltype(s.vol[0])>;
    auto D5 = std::make_shared<std::vector<Mat5<T>>>(s.vol.size());
    for (auto& r : s.rows[3]) { const Block& B = s.g.blocks[size_t(r.b)]; for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k));
      Mat5<T> m = mat5_scale(cons_from_prim(s.get(c), s.P), s.vdt[c]);
      for (int e = 0; e < s.ndir; e++) { m = mat5_axpy(m, T(1), s.al[e][c + size_t(B.stride(e))]); m = mat5_axpy(m, T(-1), s.ar[e][c]); }
      (*D5)[c] = m;
    } }
    return [D5](int f, size_t c) { return (*D5)[c].a[f / 5][f % 5]; };
  };
  judge("diagonal blocks", compare(in, 25, aos("dinv", 25), diag(F), diag(D)));
  std::vector<int> up(N, 0);
  for (auto& B : M.g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) up[size_t(B.cell(i, j, k))] = B.stride(1);
  auto lo = [](auto& s) { return [&s](int f, size_t c) { return s.al[1][c].a[f / 5][f % 5]; }; };
  auto hi = [&up](auto& s) { return [&s, &up](int f, size_t c) { return s.ar[1][c + size_t(up[c])].a[f / 5][f % 5]; }; };
  judge("line blocks, low", compare(in, 25, aos("lo", 25), lo(F), lo(D)));
  judge("line blocks, high", compare(in, 25, aos("cp", 25), hi(F), hi(D)));
  F.factor_lines(); D.factor_lines(); go("factor");
  judge("factor_lines, C", compare(in, 25, aos("cp", 25), [&](int f, size_t c) { return F.cp[c].a[f / 5][f % 5]; }, [&](int f, size_t c) { return D.cp[c].a[f / 5][f % 5]; }));
  F.solve_mean(); D.solve_mean(); go("solve_mean");
  auto dq = [](auto& s) { return [&s](int f, size_t c) { return s.dq[c].a[f]; }; };
  judge("solve_mean", compare(in, 5, aos("dq", 5), dq(F), dq(D)));
  line(G.sweeps_used() == F.sweeps_used, "sweeps used", fmt("GPU %.0f, CPU %.0f (double %.0f)", G.sweeps_used(), F.sweeps_used, D.sweeps_used));
  F.solve_scalar(0, F.dk); F.solve_scalar(1, F.dom); D.solve_scalar(0, D.dk); D.solve_scalar(1, D.dom); go("solve_scalar");
  auto x2 = [](auto& s) { return [&s](int f, size_t c) { return f ? s.dom[c] : s.dk[c]; }; };
  judge("solve_scalar", compare(in, 2, aos("x", 2), x2(F), x2(D)));
  G.clear_counts();
  F.update(); D.update(); go("update");
  judge("update", compare(in, 7, soa("q"), [&](int f, size_t c) { return F.q[f][c]; }, [&](int f, size_t c) { return D.q[f][c]; }));
  line(G.unusable() == 0 && std::labs(G.limited() - F.limited) <= 1 + F.limited / 100, "cells limited", fmt("GPU %.0f, CPU %.0f; unusable %.0f", double(G.limited()), double(F.limited), double(G.unusable())));
}

static void test_iterations(const Mesh& M, bool fast, int count) {
  Setup su = make_setup(M.c, M.g);
  Solver<float> F(M.c, M.g, M.m, su);
  Solver<double> D(M.c, M.g, M.m, su);
  wavy_state(F, 0.05); wavy_state(D, 0.05);
  GpuSolver G(F, fast);
  F.residual(); D.residual(); G.residual();
  double cfl = 5; long sc = 0;
  for (int n = 0; n < count; n++) {
    F.advance(cfl); D.advance(cfl); G.advance(cfl);
    F.residual(); D.residual(); G.residual();
    sc += F.sweeps_used;
    cfl = std::min(cfl * 1.05, 50.0);
    if (n % 10 == 9) G.commit();
  }
  G.norms_later(); G.commit(); G.wait();
  std::vector<size_t> in;
  for (auto& B : M.g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) in.push_back(size_t(B.cell(i, j, k)));
  size_t N = size_t(M.g.total);
  const float* q = G.data("q");
  printf("--- %s: %d iterations side by side, %s math\n", M.name.c_str(), count, fast ? "fast" : "safe");
  judge("state", compare(in, 7, [&](int f, size_t c) { return q[size_t(f) * N + c]; }, [&](int f, size_t c) { return F.q[f][c]; }, [&](int f, size_t c) { return D.q[f][c]; }));
  Norms a = G.norms(), b = F.norms(), d = D.norms();
  double wg = 0, wc = 0;
  for (int v = 0; v < 5; v++) if (d.r[v] > 0) { wg = std::max(wg, std::fabs(a.r[v] / d.r[v] - 1)); wc = std::max(wc, std::fabs(b.r[v] / d.r[v] - 1)); }
  line(wg <= 3 * wc + 1e-3, "residual norms", fmt("GPU - double %.2e   CPU float - double %.2e", wg, wc, 0));
  Norms fa = G.roundoff_floor(), fb = F.roundoff_floor();
  double wf_ = 0; for (int v = 0; v < 5; v++) if (fb.r[v] > 0) wf_ = std::max(wf_, std::fabs(fa.r[v] / fb.r[v] - 1));
  line(wf_ < 1e-2, "rounding estimate", fmt("largest relative difference to the CPU %.2e", wf_, 0, 0));
  line(G.unusable() == 0, "unusable cells", fmt("%.0f; sweeps in all: GPU %.0f, CPU %.0f", double(G.unusable()), double(G.sweeps_total()), double(sc)));
  // Spoil the host's values first, so that only downloaded ones can give the right force.
  for (auto& v : F.q) std::fill(v.begin(), v.end(), NAN);
  std::fill(F.mut.begin(), F.mut.end(), NAN);
  std::fill(F.grad.begin(), F.grad.end(), Grad<float>{});
  std::fill(F.tp.begin(), F.tp.end(), SstPoint<float>{});
  G.download_walls();
  auto wf = [](const std::vector<WallForce>& w) { WallForce s{}; for (auto& x : w) for (int i = 0; i < 3; i++) { s.p[i] += x.p[i]; s.f[i] += x.f[i]; } return s; };
  WallForce fd = wf(D.forces());
  WallForce fg = wf(F.forces());                          // F now holds the GPU's wall values
  double big = 1e-30, e = 0;
  for (int i = 0; i < 3; i++) { big = std::max({big, std::fabs(fd.p[i]), std::fabs(fd.f[i])}); }
  for (int i = 0; i < 3; i++) e = std::max({e, std::fabs(fg.p[i] - fd.p[i]) / big, std::fabs(fg.f[i] - fd.f[i]) / big});
  line(e < 1e-3, "wall forces through the host", fmt("relative difference to double %.2e", e, 0, 0));
}

// Exercise the production handoff independently of the diagnostic constructor.
// The borrowed geometry and state must keep their lengths for writes and restarts.
static void test_handoff(const Mesh& m) {
  Setup su = make_setup(m.c, m.g);
  Solver<float> a(m.c, m.g, m.m, su), b(m.c, m.g, m.m, su);
  wavy_state(a, 0.05);
  wavy_state(b, 0.05);
  GpuSolver copy(a), staged(b, GpuSolver::TakeHost{});
  auto equal = [&](const char* name) {
    size_t n, k;
    const float* x = copy.data(name, &n);
    const float* y = staged.data(name, &k);
    return n && n == k && std::memcmp(x, y, n*sizeof(float)) == 0;
  };
  const size_t n = m.g.total;
  auto check = [&](const Arr<float>& array, const char* name, int plane) {
    return array.size() == n && array.data() == staged.data(name) + plane*n;
  };
  bool views = check(b.vol, "geo", GEO_VOL) && check(b.dist, "geo", GEO_DIST) && check(b.mut, "tv", TV_MUT);
  for (int v = 0; v < 7; ++v) views &= check(b.q[v], "q", v) && b.q_old[v].empty();
  for (int d = 0; d < 3; ++d) {
    views &= check(b.w[d], "geo", GEO_W+d) && check(b.defect[d], "geo", GEO_DEF+d);
    for (int x = 0; x < 3; ++x)
      views &= check(b.s[d][x], "geo", GEO_S+3*d+x) && check(b.d[d][x], "geo", GEO_D+3*d+x);
  }
  line(views && copy.bytes() == staged.bytes() && equal("geo") && equal("q"), "staged geometry and initial state", m.name);
  for (auto* g : {&copy, &staged}) {
    g->residual();
    for (int i = 0; i < 4; ++i) { g->save(); g->advance(5); g->residual(); }
    g->commit(); g->wait();
  }
  line(equal("q") && equal("tv") && equal("res") && equal("q_old"), "staged update and backup", m.name);
  staged.restore();
  line(std::memcmp(staged.data("q"), copy.data("q_old"), 7*n*sizeof(float)) == 0, "staged state restore", m.name);
}

// Every stage at full size, repeated, must give the bits that 32 threads at a time give.
static void test_repeat(const Mesh& M, bool fast, int repeats) {
  Setup su = make_setup(M.c, M.g);
  Solver<float> F(M.c, M.g, M.m, su);
  wavy_state(F, 0.05);
  GpuSolver G(F, fast);
  G.residual();
  for (int n = 0; n < 5; n++) { G.advance(5); G.residual(); }
  G.commit(); G.wait();
  static const char* arrays[] = {"q", "tv", "md", "res", "vdt", "dinv", "cp", "lo", "dq", "work", "x"};
  auto snap = [&] { std::vector<std::vector<float>> s; for (auto a : arrays) { size_t n; float* p = G.data(a, &n); s.emplace_back(p, p + n); } return s; };
  auto put = [&](const std::vector<std::vector<float>>& s) { size_t i = 0; for (auto a : arrays) { memcpy(G.data(a), s[i].data(), 4 * s[i].size()); i++; } };
  printf("--- %s: %ld cells, each stage %d times at full size against 32 threads at a time, %s math\n", M.name.c_str(), M.g.interior, repeats, fast ? "fast" : "safe");
  for (const char* st : {"fill_ghosts", "gradients", "fluxes", "time_step", "jacobians", "factor", "solve_mean", "solve_scalar", "update"}) {
    auto before = snap();
    G.set_chunk(32); G.stage(st, 20); G.commit(); G.wait(); G.set_chunk(0);
    auto want = snap();
    int used = G.sweeps_used();
    long wrong = 0; int runs = 0; bool same = true;
    for (int t = 0; t < repeats; t++) {
      put(before);
      G.stage(st, 20); G.commit(); G.wait();
      long w = 0; size_t i = 0;
      for (auto a : arrays) { size_t n; const float* p = G.data(a, &n); if (memcmp(p, want[i].data(), 4 * n)) for (size_t c = 0; c < n; c++) w += memcmp(p + c, &want[i][c], 4) != 0; i++; }
      wrong += w; runs += w > 0;
      same = same && G.sweeps_used() == used;
    }
    line(wrong == 0 && same, st, fmt("%.0f of %.0f runs differ, %.0f values", runs, repeats, double(wrong)));
  }
}

int main(int argc, char** argv) {
  try {
    bool fast = argc > 1 && std::string(argv[1]) == "fast";
    auto add = [](const std::string& name, Grid g, Case c) {
      Mesh m{name, std::move(g), {}, c};
      m.m = compute_metrics(m.g); compute_wall_distance(m.g, m.m);
      return m;
    };
    auto with = [&](auto f, Mesh m) { f(m); };
    BoxSpec a; a.n[0] = 20; a.n[1] = 28; a.n[2] = 14; a.cut = 1; a.at = 12;
    BoxSpec b = a; b.cut = 0; b.at = 9; b.ends[0] = BC_INFLOW_TOTAL; b.ends[1] = BC_OUTFLOW_PRESSURE;
    Case comp = box_case(0.7), inc = box_case(0.15);
    comp.alpha_deg = 2; comp.vortex = 0;
    auto both = [&](const Mesh& m) { test_stages(m, fast); test_iterations(m, fast, 50); };
    with(test_handoff, add("3D multiblock transfer", make_box(a), comp));
    with(test_handoff, add("incompressible transfer", make_box(b), inc));
    with(both, add("wavy box cut along j", make_box(a), comp));
    // The other schemes and models.
    auto variant = [&](const char* name, int flux, int lim, bool sa, bool qcr) {
      Case c = comp; c.flux = flux; c.limiter = lim; c.qcr = qcr;
      if (sa) set_turbulence(c, "SA");
      with(both, add(name, make_box(a), c));
    };
    variant("box, SA, HLLC, Koren", CFD_FLUX_HLLC, CFD_LIM_KOREN, true, false);
    variant("box, SA with QCR, AUSM, WENO", CFD_FLUX_AUSM, CFD_LIM_WENO, true, true);
    variant("box, SST with QCR, HLLC, minmod", CFD_FLUX_HLLC, CFD_LIM_MINMOD, false, true);
    Case sinc = inc; set_turbulence(sinc, "SA");
    with(both, add("box, SA, incompressible", make_box(b), sinc));
    with(both, add("wavy box cut along i", make_box(b), inc));
    struct stat st;
    std::string naca = "../grids/naca0012/coarse";
    if (stat((naca + "/grid.x").c_str(), &st) == 0) {
      with(both, add("naca0012 coarse, Mach 0.15 inc", read_grid(naca), read_case("../cases/naca0012_a10.json")));
      with(both, add("naca0012 coarse, compressible", read_grid(naca), read_case("../cases/naca0012_a10_comp.json")));
    } else printf("note: %s not found, skipped\n", naca.c_str());
    BoxSpec big; big.n[0] = 96; big.n[1] = 48; big.n[2] = 48; big.cut = 2; big.at = 20;
    with([&](const Mesh& m) { test_repeat(m, fast, 5); }, add("box", make_box(big), comp));
    if (stat((naca + "/grid.x").c_str(), &st) == 0)
      with([&](const Mesh& m) { test_repeat(m, fast, 10); }, add("naca0012 coarse", read_grid(naca), read_case("../cases/naca0012_a10.json")));
  } catch (std::exception& e) { fprintf(stderr, "test_gpu: %s\n", e.what()); return 2; }
  printf("test_gpu: %d failure(s)\n", failures);
  return failures != 0;
}
