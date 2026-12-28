// Free stream on a wavy, stretched, cut and re-indexed mesh; cut against uncut; boundary formulas.
#include <cmath>
#include <limits>
#include "../core/solver.h"
#include <memory>
#include "core_grids.h"

static Case make_case(double mach, bool inc, double alpha) {
  Case c; c.name = "test"; c.mach = mach; c.reynolds = 1000; c.alpha_deg = alpha; c.incompressible = inc; c.turbulence_model = "SSTm"; return c;
}
template <class T> static double state_error(const Solver<T>& s) {
  double e = 0;
  double u = s.su.speed * std::cos(s.alpha), w = s.su.speed * std::sin(s.alpha);
  for (auto& B : s.g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
    Prim<T> q = s.get(size_t(B.cell(i, j, k)));
    e = std::max({e, std::fabs(double(q.rho) - 1), std::fabs(double(q.u) - u), std::fabs(double(q.v)), std::fabs(double(q.w) - w), std::fabs(double(q.dp))});
  }
  return e;
}
template <class T> static void free_stream(const char* name, bool inc) {
  Case c = make_case(inc ? 0.1 : 0.8, inc, 7);
  Sides t{BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_FARFIELD};
  Orient o{{2, 0, 1}, {true, false, true}};
  Grid g = two_blocks(12, 5, 8, 10, wavy, t, o); Metrics m = compute_metrics(g); Setup su = make_setup(c, g);
  Solver<T> s(c, g, m, su); s.initialize(); s.residual();
  Norms r = s.norms(), f = s.roundoff_floor(); double big = 0;
  for (int v = 0; v < 3; v++) if (!(v == 2 && inc)) big = std::max(big, r.r[v] / f.r[v]);
  CHECK(big < 3, "%s: residual of uniform flow is %.1f times the rounding estimate", name, big);
  for (int i = 0; i < 100; i++) { s.advance(50); s.residual(); }
  double e = state_error(s), eps = std::numeric_limits<T>::epsilon();
  CHECK(e < 50 * eps, "%s: free stream drifted by %.1f eps in 100 iterations", name, e / eps);
  printf("  %s: residual / rounding estimate %.2f, drift after 100 iterations %.1f eps\n", name, big, e / eps);
}

static double field(int v, double x, double y, double z) {
  double s = std::sin(3 * x + 0.3 * v) * std::cos(2 * y - v) + 0.5 * std::sin(4 * z + x);
  switch (v) { case 0: return 1 + 0.05 * s; case 1: return 0.5 + 0.1 * s; case 2: return 0.1 * s; case 3: return 0.05 * s; case 4: return 0.03 * s; case 5: return 1e-3 * (1.2 + s / 1.5); default: return 5 + 2 * s; }
}
static void cut_uncut(bool inc) {
  const int ni = 9, cut = 4, nj = 6, nk = 6;
  Case c = make_case(inc ? 0.1 : 0.8, inc, 3);
  Sides t{BC_FARFIELD, BC_OUTFLOW_PRESSURE, BC_SYMMETRY, BC_FARFIELD, BC_WALL, BC_SLIP_WALL};
  Map f = [](double a, double b, double cc) { P3 p = wavy(a, b, cc); return p; };
  Grid u = one_block(ni, nj, nk, f, t); Metrics mu = compute_metrics(u); compute_wall_distance(u, mu); Setup su = make_setup(c, u);
  auto run = [&](const Grid& g, const Metrics& m) {
    std::unique_ptr<Solver<double>> s(new Solver<double>(c, g, m, su)); s->initialize();
    for (auto& B : g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
      size_t a = size_t(B.cell(i, j, k)); for (int v = inc; v < 7; v++) s->q[v][a] = field(v, m.c[0][a], m.c[1][a], m.c[2][a]);
    }
    s->residual(); return s;
  };
  auto a = run(u, mu); double worst = 0; int n = 0;
  for (Orient o : rotations()) {
    Grid g = two_blocks(ni, cut, nj, nk, f, t, o); Metrics m = compute_metrics(g); compute_wall_distance(g, m); auto b = run(g, m);
    for (int k = 0; k < nk; k++) for (int j = 0; j < nj; j++) for (int i = 0; i < ni; i++) {
      size_t p = size_t(u.blocks[0].cell(i, j, k)), q = size_t(cut_cell(g, cut, o, ni, i, j, k, nj, nk));
      const double *x = &a->res[p].c0, *y = &b->res[q].c0;
      double V = mu.vol[p];
      for (int v = 0; v < 5; v++) worst = std::max(worst, std::fabs(x[v] - y[v]) / V);
      worst = std::max({worst, std::fabs(a->rest[p].k - b->rest[q].k) / V / 1e-2, std::fabs(a->rest[p].om - b->rest[q].om) / V / 1e3});
    }
    n++;
  }
  CHECK(worst < 1e-9, "cut and uncut residuals differ by %.2e", worst);
  printf("  %s: %d orientations, largest residual difference cut/uncut %.1e\n", inc ? "incompressible" : "compressible", n, worst);
}

template <class T> static double gap(Prim<T> a, Prim<T> b) {
  return std::max({std::fabs(double(a.rho - b.rho)), std::fabs(double(a.u - b.u)), std::fabs(double(a.v - b.v)), std::fabs(double(a.w - b.w)), std::fabs(double(a.dp - b.dp))});
}
static void boundary_states() {
  for (int inc = 0; inc < 2; inc++) {
    Params<double> P{}; P.gamma = 1.4; P.p_inf = inc ? 0 : 1 / 1.4; P.beta = 2; P.incompressible = inc; P.k_inf = 1e-6; P.om_inf = 1;
    double U = inc ? 1 : 0.3, al = 0.2; Stream<double> S{{std::cos(al), 0, std::sin(al)}, U};
    Prim<double> f{1, U * S.dir.x, 0, U * S.dir.z, 0, 1e-6, 1}; Vec3<double> in{-0.6, 0, -0.8}, out{0.8, 0, 0.6};
    for (auto n : {in, out}) CHECK(gap(farfield_state(f, f, n, P), f) < 1e-14, "far field changes the free stream");
    CHECK(gap(inflow_state(f, in, S, P), f) < 1e-14, "inflow changes the free stream"); CHECK(gap(outflow_state(f, out, P), f) < 1e-14, "outflow changes the free stream");
    Prim<double> q = f; q.dp = 0.01; q.u *= 1.05; if (!inc) q.rho = 1.02;
    Prim<double> b = inflow_state(q, in, S, P); double v2 = b.u * b.u + b.w * b.w;
    if (inc) CHECK(std::fabs(b.dp + 0.5 * v2 - 0.5 * U * U) < 1e-14, "inflow total pressure");
    else {
      double T0 = 1 + 0.2 * U * U, t = temperature(b, P) + 0.2 * v2, p0 = (P.p_inf + b.dp) * std::pow(T0 / temperature(b, P), 3.5);
      CHECK(std::fabs(t - T0) < 1e-13, "inflow total temperature"); CHECK(std::fabs(p0 - std::pow(T0, 3.5) / 1.4) < 1e-13, "inflow total pressure");
    }
    CHECK(std::fabs(outflow_state(q, out, P).dp) < 1e-15, "outflow pressure");
    // Pressure raised inside only: the acoustic wave leaves, the boundary takes about half of the jump.
    Prim<double> p = f; p.dp = 1e-4; Prim<double> s = farfield_state(p, f, out, P);
    CHECK(s.dp > 0.2e-4 && s.dp < 0.8e-4, "far-field pressure %.3e for an inner jump of 1e-4", s.dp);
  }
}

int main() {
  free_stream<double>("double, compressible", false); free_stream<double>("double, incompressible", true);
  free_stream<float>("single, compressible", false); free_stream<float>("single, incompressible", true);
  cut_uncut(false); cut_uncut(true); boundary_states();
  return finish("test_core_solver");
}
