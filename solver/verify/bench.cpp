// Speed of one full iteration (residual + implicit step): CPU float on all cores, GPU, and both at once.
//   bench [full|stages|gpu] cells...     cells: 37 150 1000 (thousands); stages: time of each loop, no mix;
//                                        gpu: the same without the CPU
// Mixed: the CPU takes the first k-layers of the box and the GPU the rest, at the same time, each as a mesh of
// its own. After each iteration they exchange two layers of the state and one of gradients and eddy viscosity.
// Two simplifications favour the mix: gradients at the cut are one iteration old, and the implicit sweeps do
// not couple across the cut. A split that does couple them would synchronize up to 160 more times per iteration.
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include "../metal/gpu.h"
#include "../metal/shared.h"
#include "gpu_meshes.h"

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static double load() { double l[3] = {}; getloadavg(l, 3); return l[0]; }

struct Mixed {
  Grid& g; Setup su;
  BoxPart a, b;
  std::unique_ptr<Solver<float>> C, H;     // CPU part; host of the GPU part
  std::unique_ptr<GpuSolver> G;
  size_t layer;
  Mixed(const Case& c, Grid& whole, const Metrics& m, int cut) : g(whole), su(make_setup(c, whole)) {
    int nk = g.blocks[0].nk;
    layer = size_t(g.blocks[0].stride(2));
    a = cut_box(g, m, 0, cut); b = cut_box(g, m, cut, nk);
    C = std::make_unique<Solver<float>>(c, a.g, a.m, su);
    H = std::make_unique<Solver<float>>(c, b.g, b.m, su);
  }
  void start(const std::vector<float>* q) {     // state of the whole box, ghosts included
    for (int v = 0; v < 7; v++) {
      memcpy(C->q[v].data(), q[v].data(), 4 * C->q[v].size());
      memcpy(H->q[v].data(), q[v].data() + layer * size_t(b.lo), 4 * H->q[v].size());
    }
    G = nullptr;
    G = std::make_unique<GpuSolver>(*H, false, true);
    residual(); exchange();
  }
  void residual() { G->residual(); G->commit(); C->residual(); G->wait(); }
  void exchange() {
    size_t n = size_t(a.g.blocks[0].nk), N = H->q[0].size();
    float *q = G->data("q"), *t = G->data("tv");
    Grad<float>* gr = reinterpret_cast<Grad<float>*>(G->data("grad"));
    for (int v = 0; v < 7; v++) {
      memcpy(q + size_t(v) * N, C->q[v].data() + n * layer, 8 * layer);                  // CPU layers n-2, n-1 -> ghosts
      memcpy(C->q[v].data() + (n + 2) * layer, q + size_t(v) * N + 2 * layer, 8 * layer);
    }
    for (size_t c = 0; c < layer; c++) {
      size_t ci = (n + 1) * layer + c, cg = ci + layer, gi = 2 * layer + c, gg = layer + c;
      gr[gg] = C->grad[ci]; t[TV_MUT * N + gg] = C->mut[ci]; t[TV_SIGK * N + gg] = C->tp[ci].sigk; t[TV_SIGW * N + gg] = C->tp[ci].sigw;
      C->grad[cg] = gr[gi]; C->mut[cg] = t[TV_MUT * N + gi]; C->tp[cg].sigk = t[TV_SIGK * N + gi]; C->tp[cg].sigw = t[TV_SIGW * N + gi];
    }
  }
  double iterate(double cfl) {               // returns the time the CPU part took
    G->advance(cfl); G->residual(); G->commit();
    double t = now();
    C->advance(cfl); C->residual();
    t = now() - t;
    G->wait();
    exchange();
    return t;
  }
};

static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }
static void row(const char* what, std::vector<double> t, double cells, const std::string& note) {
  double lo = *std::min_element(t.begin(), t.end()), hi = *std::max_element(t.begin(), t.end()), m = median(t);
  printf("  %-22s %8.2f ms   %7.2f M cells/s   spread %4.1f%%   load %.1f   %s\n", what, 1e3 * m, cells / m / 1e6, 100 * (hi - lo) / m, load(), note.c_str());
  fflush(stdout);
}

static void bench(int k, bool stages, bool gpu_only) {
  BoxSpec s;
  if (k <= 40) { s.n[0] = 32; s.n[1] = 48; s.n[2] = 24; } else if (k <= 200) { s.n[0] = 64; s.n[1] = 48; s.n[2] = 48; } else { s.n[0] = 120; s.n[1] = 80; s.n[2] = 96; }
  Case c = box_case(0.7); c.alpha_deg = 1; c.vortex = 0;
  Grid g = make_box(s);
  Metrics m = compute_metrics(g); compute_wall_distance(g, m);
  Setup su = make_setup(c, g);
  double cells = double(g.interior), cfl = 20;
  printf("box %d x %d x %d = %ld cells (%d with ghosts)\n", s.n[0], s.n[1], s.n[2], g.interior, g.total);
  std::vector<float> start[7];
  int n = std::max(3, int(6e6 / cells)); n = std::min(n, 40);
  std::string sweeps;
  {
    Solver<float> F(c, g, m, su);
    wavy_state(F, 0.05);
    { GpuSolver G(F); G.residual(); for (int i = 0; i < 20; i++) { G.advance(5); G.residual(); } G.commit(); G.wait(); G.download_state(); }
    for (int v = 0; v < 7; v++) start[v] = F.q[v];
    auto reset = [&] { for (int v = 0; v < 7; v++) F.q[v] = start[v]; };
    std::vector<double> t; long sw = 0;
    for (int r = 0; r < 3 && !gpu_only; r++) {
      reset(); F.residual(); F.advance(cfl); F.residual();
      double t0 = now(); sw = 0;
      for (int i = 0; i < n; i++) { F.advance(cfl); F.residual(); sw += F.sweeps_used; }
      t.push_back((now() - t0) / n);
    }
    if (stages && !gpu_only) {
      auto T = [&](const char* w, auto f) { double x = now(); f(); printf("      CPU %-14s %7.2f ms\n", w, 1e3 * (now() - x)); };
      T("residual", [&] { F.residual(); }); T("time_step", [&] { F.time_step(cfl); }); T("jacobians", [&] { F.jacobians(); }); T("factor", [&] { F.factor_lines(); });
      T("solve_mean", [&] { F.solve_mean(); }); T("solve_scalar", [&] { F.solve_scalar(0, F.dk); F.solve_scalar(1, F.dom); }); T("update", [&] { F.update(); });
    }
    // Free what only the CPU step needs, to stay below 1.5 GB with the GPU buffers.
    for (int e = 0; e < 3; e++) { std::vector<Mat5<float>>().swap(F.al[e]); std::vector<Mat5<float>>().swap(F.ar[e]); }
    std::vector<Mat5<float>>().swap(F.cp); std::vector<Lu5<float>>().swap(F.lu);
    if (!gpu_only) row("CPU, all cores", t, cells, "mean-flow sweeps " + std::to_string(double(sw) / n).substr(0, 4));
    reset();
    for (int fast = 0; fast < 2; fast++) {
      GpuSolver G(F, fast);
      t.clear(); double busy = 0;
      for (int r = 0; r < 3; r++) {
        G.upload_state(); G.residual(); G.advance(cfl); G.residual(); G.commit(); G.wait(); G.clear_counts();
        double t0 = now(), b0 = G.gpu_seconds();
        for (int i = 0; i < n; i++) { G.advance(cfl); G.residual(); if (i % 5 == 4) G.commit(); }
        G.commit(); G.wait();
        t.push_back((now() - t0) / n); busy = (G.gpu_seconds() - b0) / n;
      }
      char note[160]; snprintf(note, sizeof note, "GPU busy %.2f ms, sweeps %.1f, %.0f floats per cell", 1e3 * busy, double(G.sweeps_total()) / n, G.bytes() / 4 / g.total);
      row(fast ? "GPU, fast math" : "GPU, safe math", t, cells, note);
      if (stages && !fast) for (const char* st : {"fill_ghosts", "gradients", "fluxes", "time_step", "jacobians", "factor", "solve_mean", "solve_scalar", "update"}) {
        // in order, each in a command buffer of its own
        double sum = 0; int reps = 5;
        for (int r = 0; r < reps; r++) {
          for (const char* q : {"fill_ghosts", "gradients", "fluxes", "time_step", "jacobians", "factor", "solve_mean", "solve_scalar", "update"}) {
            double b0 = G.gpu_seconds(); G.stage(q, cfl); G.commit(); G.wait();
            if (!strcmp(q, st)) sum += G.gpu_seconds() - b0;
          }
        }
        printf("      %-14s %7.2f ms\n", st, 1e3 * sum / reps);
      }
    }
  }
  if (stages) return;
  int nk = g.blocks[0].nk;
  for (int pct : {5, 10, 15, 20, 30, 40, 50}) {
    int cut = std::max(2, int(std::lround(nk * pct / 100.0)));
    if (cut > nk - 2) continue;
    Mixed M(c, g, m, cut);
    if (pct == 20 && k <= 40) {              // the two parts together give the residual of the whole box
      Solver<float> F(c, g, m, su);
      for (int v = 0; v < 7; v++) F.q[v] = start[v];
      F.residual(); M.start(start); M.residual();
      double e = 0, z = 0; const float* r = M.G->data("res");
      const Block& W = g.blocks[0];
      for (int kk = 0; kk < nk; kk++) for (int j = 0; j < W.nj; j++) for (int i = 0; i < W.ni; i++) {
        size_t x = size_t(W.cell(i, j, kk)); const float* f = reinterpret_cast<const float*>(&F.res[x]);
        for (int v = 0; v < 5; v++) {
          double have = kk < cut ? reinterpret_cast<const float*>(&M.C->res[x])[v] : r[7 * (x - M.layer * size_t(cut)) + size_t(v)];
          double d = (have - f[v]) / F.vol[x], y = f[v] / F.vol[x];
          e += d * d; z += y * y;
        }
      }
      printf("  check: residual of the split box against the whole one, relative %.1e\n", std::sqrt(e / z));
    }
    std::vector<double> t, wc, wg;
    for (int r = 0; r < 3; r++) {
      M.start(start); M.iterate(cfl);
      double t0 = now(), b0 = M.G->gpu_seconds(), cpu = 0;
      for (int i = 0; i < n; i++) cpu += M.iterate(cfl);
      t.push_back((now() - t0) / n); wc.push_back(cpu / n); wg.push_back((M.G->gpu_seconds() - b0) / n);
    }
    char what[40], note[120];
    snprintf(what, sizeof what, "both, CPU share %.1f%%", 100.0 * cut / nk);
    snprintf(note, sizeof note, "CPU part %.2f ms, GPU part %.2f ms", 1e3 * median(wc), 1e3 * median(wg));
    row(what, t, cells, note);
  }
}

int main(int argc, char** argv) {
  bool gpu_only = argc > 1 && !strcmp(argv[1], "gpu"), stages = gpu_only || (argc > 1 && !strcmp(argv[1], "stages"));
  try {
    printf("median of 3 repeats; spread = (max - min) / median; load = 1-minute average of the whole Mac\n");
    for (int i = 2; i < argc; i++) bench(atoi(argv[i]), stages, gpu_only);
    if (argc < 3) { bench(37, stages, gpu_only); bench(150, stages, gpu_only); }
  } catch (std::exception& e) { fprintf(stderr, "bench: %s\n", e.what()); return 1; }
}
