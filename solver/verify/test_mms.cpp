// Order of accuracy of the mean flow with the manufactured solution of mms_generated.h (see tools/mms.md).
//
//   test_mms                judged sets, about 10 minutes, 2.3 million cells at most (take runs/.lock); exit code 0 if every judged order passes
//   test_mms --full         adds runs without friction, the limiter, single precision
//   test_mms --one comp|inc uniform|wavy 2|3 MU none|albada DROP N [N ...]      one set, for finding causes
//   test_mms --json FILE    writes all errors for tools/plots.py order
//
// How it works without touching core/: the mesh covers the test region plus two more layers of real cells on
// each open side. Those layers are reset to the exact state after every step and their equations are switched
// off, so the test region sees exact values in both neighbour layers and no boundary condition of the solver.
// Turbulence is off because k = 0, which makes the eddy viscosity zero.
//
// Judged (PLAN.md section 9): order between the two finest meshes at least 1.8, for the L1 and L2 error of
// every flow variable, limiter off, double precision. 2-D up to 128^2 cells, 3-D up to 64^3, and up to 128^3 for the
// one set that settles last. Everything else is printed for information.
//
// Two choices were changed on 24 Dec 2026, after 4 of 64 orders had failed on meshes up to 32^3. The limit was not:
// - 3-D meshes are finer. In the compressible 3-D uniform sets the h^2 and h^3 parts of the error have opposite signs
//   (orders 3.2, then 1.4, then 1.8 and 2.0), so 32^3 cells do not show the final order yet.
// - Incompressible flow with the velocity given on all sides fixes the pressure only up to a constant. There dp is
//   judged about its mean ("dp-mean"); its raw order is still printed (1.3-1.5 on the wavy mesh, mu = 0.05).
//   The level is judged in extra sets with a pressure outlet, where the flow does fix it.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <memory>
#include "../core/solver.h"
#include "mms_generated.h"

static constexpr int PAD = 2;
static constexpr double LIMIT = 1.8;
static const char* VAR[5] = {"rho", "u", "v", "w", "dp"};
static const char* EQN[5] = {"mass", "x-mom", "y-mom", "z-mom", "energy"};

struct Err { double l1 = 0, l2 = 0, mx = 0; };
struct Level { int n = 0; Err e[5], level_free; double level = 0; int iter = 0; double drop = 0, res = 0, sec = 0; bool ok = false; };
struct Setting { bool inc, wavy, two_d; double mu; int limiter; bool outlet = false; };   // outlet: see solve()

// Smooth map from index space to x, y, z. The wavy one mixes stretching (neighbour cells of different size)
// and shearing (cells that are not rectangles); it is a fixed function, so refined meshes are nested.
static void place(const Setting& s, double a, double b, double c, double* X) {
  const double w = 2 * M_PI;
  X[0] = a; X[1] = b; X[2] = c;
  if (!s.wavy) return;
  if (s.two_d) {
    X[0] += 0.05 * std::sin(w * a + 0.4) + 0.04 * std::sin(w * a + 0.9) * std::sin(w * c + 0.5);
    X[2] += 0.05 * std::sin(w * c + 1.1) + 0.04 * std::cos(w * a + 0.2) * std::sin(w * c + 0.8);
  } else {
    X[0] += 0.04 * std::sin(w * a + 0.4) + 0.03 * std::sin(w * a + 0.9) * std::sin(w * b + 0.5) * std::cos(w * c + 0.1);
    X[1] += 0.04 * std::sin(w * b + 0.7) + 0.03 * std::cos(w * a + 0.2) * std::sin(w * b + 0.4) * std::sin(w * c + 0.6);
    X[2] += 0.04 * std::sin(w * c + 1.1) + 0.03 * std::sin(w * a + 0.7) * std::cos(w * b + 0.2) * std::sin(w * c + 0.9);
  }
}

static Grid make_grid(const Setting& s, int n) {
  Grid g; Block B;
  int m = n + 2 * PAD;
  B.ni = B.nj = m; B.nk = s.two_d ? 1 : m; B.offset = 0;
  double h = 1.0 / n;
  for (int k = 0; k <= B.nk; k++) for (int j = 0; j <= B.nj; j++) for (int i = 0; i <= B.ni; i++) {
    double X[3], a = (i - PAD) * h, b = (j - PAD) * h, c = (k - PAD) * h;
    if (s.two_d) { place(s, a, 0, b, X); X[1] = 1 - k; }        // i along x, j along z, k along -y
    else place(s, a, b, c, X);
    B.x.push_back(X[0]); B.y.push_back(X[1]); B.z.push_back(X[2]);
  }
  int pi = B.ni + 1, pj = B.nj + 1, pk = B.nk + 1;
  int far = BC_FARFIELD, side = s.two_d ? int(BC_SYMMETRY) : far;
  g.patches = {{side, 0, 1, {1, pi, 1, pj}, 1, ""}, {side, 0, 2, {1, pi, 1, pj}, 2, ""}, {far, 0, 3, {1, pj, 1, pk}, 3, ""},
               {far, 0, 4, {1, pj, 1, pk}, 4, ""}, {far, 0, 5, {1, pk, 1, pi}, 5, ""}, {far, 0, 6, {1, pk, 1, pi}, 6, ""}};
  g.blocks.push_back(std::move(B));
  check_and_link(g);
  return g;
}

template <class T> struct Problem {
  Setting set; int n; Grid g; Metrics m; Case c; std::unique_ptr<Solver<T>> s;
  Params<double> P{};                       // exact constants; Solver<float> holds rounded ones
  std::vector<size_t> in, pad;              // cells of the test region, cells held at the exact state
  std::vector<std::pair<size_t, size_t>> open;   // outlet layer cell, test cell its velocity error is taken from
  std::vector<Prim<double>> exact;          // per entry of the cell buffer
  std::vector<Flux5<double>> source;
  double volume = 0;

  Problem(const Setting& st, int n_) : set(st), n(n_), g(make_grid(st, n_)), m(compute_metrics(g)) {
    c.name = "mms"; c.mach = 0.5; c.incompressible = st.inc;
    Setup su{};
    su.mach = 0.5; su.speed = st.inc ? 1 : 0.5; su.mu = st.mu; su.k_inf = 0; su.om_inf = 1; su.beta = 1; su.suth = 0.368;
    su.vortex = false; su.limiter = st.limiter;
    s = std::make_unique<Solver<T>>(c, g, m, su);
    P.gamma = 1.4; P.p_inf = st.inc ? 0 : 1 / 1.4; P.prandtl = 0.72; P.prandtl_t = 0.9; P.mu_inf = st.mu; P.suth = 0.368;
    P.beta = 1; P.om_inf = 1; P.incompressible = st.inc;
    const Block& B = g.blocks[0];
    exact.resize(size_t(g.total)); source.resize(size_t(g.total));
    auto inner = [&](int i, int nn) { return i >= PAD && i < nn - PAD; };
    s->initialize();
    for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
      size_t a = size_t(B.cell(i, j, k));
      bool ok = inner(i, B.ni) && inner(j, B.nj) && (st.two_d || inner(k, B.nk));
      (ok ? in : pad).push_back(a);
      if (st.outlet && i >= B.ni - PAD && inner(j, B.nj) && (st.two_d || inner(k, B.nk))) open.push_back({a, size_t(B.cell(B.ni - PAD - 1, j, k))});
      if (ok) volume += m.vol[a];
      exact[a] = mms_state<double>(m.c[0][a], m.c[1][a], m.c[2][a], P, st.two_d);
      source[a] = mms_source<double>(m.c[0][a], m.c[1][a], m.c[2][a], P, st.two_d);
      put_exact(a);
    }
  }
  void put_exact(size_t a) {
    auto& e = exact[a];
    s->put(a, {T(e.rho), T(e.u), T(e.v), T(e.w), T(e.dp), T(0), T(1)});
  }
  // The held layers after a step: exact, but at an outlet (x max) only the pressure and density are exact and the
  // velocity carries the same error as the last test cell.
  void hold() {
    for (size_t a : pad) put_exact(a);
    for (auto& o : open) for (int v = 1; v < 4; v++) {
      auto x = [&](size_t a) { auto& e = exact[a]; return v == 1 ? e.u : v == 2 ? e.v : e.w; };
      s->q[v][o.first] = T(x(o.first) + double(s->q[v][o.second]) - x(o.second));
    }
  }
  // Residual minus source in the test region; zero in the held layers.
  void residual() {
    s->residual();
    for (size_t a : in) {
      auto& r = s->res[a]; auto& q = source[a]; double v = m.vol[a];
      r.c0 = T(double(r.c0) - v * q.c0); r.mx = T(double(r.mx) - v * q.mx); r.my = T(double(r.my) - v * q.my);
      r.mz = T(double(r.mz) - v * q.mz); r.e = T(double(r.e) - v * q.e);
    }
    for (size_t a : pad) s->res[a] = Flux5<T>{};
  }
  double norm() const {                     // rms of the imbalance per volume over all equations
    double t = 0;
    for (size_t a : in) { auto& r = s->res[a]; double v = 1 / m.vol[a];
      for (T x : {r.c0, r.mx, r.my, r.mz, r.e}) t += double(x) * v * double(x) * v; }
    return std::sqrt(t / double(in.size()));
  }
  template <class F> void measure(F value, Err* e) const {   // value(cell, 5 numbers); volume weighted
    for (int v = 0; v < 5; v++) e[v] = Err{};
    for (size_t a : in) {
      double x[5]; value(a, x);
      for (int v = 0; v < 5; v++) { double y = std::fabs(x[v]); e[v].l1 += y * m.vol[a]; e[v].l2 += y * y * m.vol[a]; e[v].mx = y > e[v].mx || !(y == y) ? y : e[v].mx; }
    }
    for (int v = 0; v < 5; v++) { e[v].l1 /= volume; e[v].l2 = std::sqrt(e[v].l2 / volume); }
  }
  void solution_error(Err* e) const {
    measure([&](size_t a, double* x) { auto q = s->get(a); auto& t = exact[a];
      x[0] = double(q.rho) - t.rho; x[1] = double(q.u) - t.u; x[2] = double(q.v) - t.v; x[3] = double(q.w) - t.w; x[4] = double(q.dp) - t.dp; }, e);
  }
  void residual_error(Err* e) const {
    measure([&](size_t a, double* x) { auto& r = s->res[a]; double v = 1 / m.vol[a];
      x[0] = double(r.c0) * v; x[1] = double(r.mx) * v; x[2] = double(r.my) * v; x[3] = double(r.mz) * v; x[4] = double(r.e) * v; }, e);
  }
  bool laminar() const { for (T x : s->mut) if (x != T(0)) return false; return true; }

  // Drives the test region to steady state. The run starts from the exact state, so the first imbalance is the
  // truncation error itself; a fall by "drop" leaves an iteration error of about that fraction of the
  // discretization error. Double precision cannot always go lower than 1e-7 of it on fine uniform meshes.
  Level solve(double drop, int max_iter) {
    auto t0 = std::chrono::steady_clock::now();
    Level L; L.n = n; double top = 0, best = 1e300, cfl = 20; int since = 0;
    s->sweeps = 40;
    for (L.iter = 0;; L.iter++) {
      residual();
      double r = norm(); L.res = r; top = std::max(top, r); L.drop = r / top;
      if (!std::isfinite(r)) break;
      if (r <= drop * top) { L.ok = true; break; }
      if (r < 0.7 * best) { best = r; since = 0; } else since++;
      if (since > 40) { L.ok = sizeof(T) == 4 || r <= 1e-5 * top; break; }   // flat at the rounding level
      if (L.iter >= max_iter) break;
      s->save(); s->time_step(cfl);
      for (size_t a : pad) s->vdt[a] = T(1e12);                      // holds the update of these cells at zero
      s->jacobians(); s->factor_lines(); s->solve_mean(); s->update();
      hold();
      cfl = std::min(cfl * 1.3, 1e4);
    }
    if (!laminar()) { printf("eddy viscosity is not zero\n"); L.ok = false; }
    solution_error(L.e);
    for (size_t a : in) L.level += (double(s->q[4][a]) - exact[a].dp) * m.vol[a] / volume;
    Err e[5];
    measure([&](size_t a, double* x) { x[0] = x[1] = x[2] = x[3] = 0; x[4] = double(s->q[4][a]) - exact[a].dp - L.level; }, e);
    L.level_free = e[4];
    L.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return L;
  }
};

static bool used(const Setting& s, int v, bool eq) {     // variables (or equations) that exist in this setting
  if (v == 2 && s.two_d) return false;
  if (s.inc && (eq ? v == 4 : v == 0)) return false;
  return true;
}
static double order(const Level& a, const Level& b, double x, double y) { return std::log(x / y) / std::log(double(b.n) / a.n); }

static FILE* json = nullptr; static bool first_set = true; static int failures = 0, judged = 0; static double lowest = 1e9;

static std::string label(const Setting& s, const char* what, const char* prec) {
  char t[240];
  snprintf(t, sizeof t, "%s, %s, %s mesh, mu %g, limiter %s, %s%s, %s", s.inc ? "incompressible" : "compressible", s.two_d ? "2-D" : "3-D",
           s.wavy ? "wavy" : "uniform", s.mu, s.limiter ? "van Albada" : "off", prec, s.outlet ? ", pressure outlet" : "", what);
  return t;
}

// kind: "solution" or "truncation..."; returns nothing, counts failures when judge is set
static void report(const Setting& s, const char* what, const char* prec, const std::vector<Level>& L, bool judge) {
  bool eq = std::strncmp(what, "solution", 8) != 0;
  printf("\n%s%s\n", label(s, what, prec).c_str(), judge ? "  [judged]" : "");
  if (!eq) for (auto& l : L) {
    printf("  N %3d: %4d steps, imbalance fell to %.1e of its start, now %.1e, %.1f s%s\n", l.n, l.iter, l.drop, l.res, l.sec, l.ok ? "" : "  NOT CONVERGED");
    if (!l.ok && judge) failures++;
  }
  printf("  %-7s %4s %10s %6s %10s %6s %10s %6s\n", eq ? "eqn" : "var", "N", "L1", "order", "L2", "order", "max", "order");
  const bool floating = !eq && s.inc && !s.outlet;                               // pressure level not fixed by the flow
  auto ok_to_judge = [&](int v) { return judge && !(floating && v == 4); };
  auto shown = [&](int v) { return used(s, v, eq) && L[0].e[v].l1 > 0; };       // mass has no viscous flux
  for (int v = 0; v < 5; v++) if (shown(v)) for (size_t i = 0; i < L.size(); i++) {
    const Err& e = L[i].e[v]; const char* name = eq ? EQN[v] : VAR[v];
    if (!i) { printf("  %-7s %4d %10.3e %6s %10.3e %6s %10.3e\n", name, L[i].n, e.l1, "", e.l2, "", e.mx); continue; }
    const Err& p = L[i - 1].e[v];
    double o1 = order(L[i - 1], L[i], p.l1, e.l1), o2 = order(L[i - 1], L[i], p.l2, e.l2), o3 = order(L[i - 1], L[i], p.mx, e.mx);
    bool last = i + 1 == L.size(), bad = ok_to_judge(v) && last && !(o1 >= LIMIT && o2 >= LIMIT);
    printf("  %-7s %4d %10.3e %6.2f %10.3e %6.2f %10.3e %6.2f%s\n", "", L[i].n, e.l1, o1, e.l2, o2, e.mx, o3, bad ? "  BELOW 1.8" : "");
    if (ok_to_judge(v) && last) { judged++; failures += bad; lowest = std::min(lowest, std::min(o1, o2)); }
  }
  if (!eq && s.inc) for (size_t i = 0; i < L.size(); i++) {
    const Err& e = L[i].level_free;
    printf("  %-7s %4d %10.3e", i ? "" : "dp-mean", L[i].n, e.l1);
    if (i) { const Err& p = L[i - 1].level_free; printf(" %6.2f %10.3e %6.2f %10.3e %6.2f", order(L[i - 1], L[i], p.l1, e.l1), e.l2, order(L[i - 1], L[i], p.l2, e.l2), e.mx, order(L[i - 1], L[i], p.mx, e.mx)); }
    else printf(" %6s %10.3e %6s %10.3e %6s", "", e.l2, "", e.mx, "");
    bool bad = false;
    if (judge && floating && i && i + 1 == L.size()) {
      const Err& p = L[i - 1].level_free;
      double o = std::min(order(L[i - 1], L[i], p.l1, e.l1), order(L[i - 1], L[i], p.l2, e.l2));
      bad = !(o >= LIMIT); judged++; failures += bad; lowest = std::min(lowest, o);
    }
    printf("   mean %+.3e%s\n", L[i].level, bad ? "  BELOW 1.8" : "");
  }
  if (!json) return;
  fprintf(json, "%s\n  {\"name\": \"%s\", \"what\": \"%s\", \"equations\": \"%s\", \"dimensions\": %d, \"mesh\": \"%s\", \"mu\": %g, \"limiter\": \"%s\", \"precision\": \"%s\", \"outlet\": %s, \"judged\": %s, \"levels\": [",
          first_set ? "" : ",", label(s, what, prec).c_str(), what, s.inc ? "incompressible" : "compressible", s.two_d ? 2 : 3, s.wavy ? "wavy" : "uniform", s.mu,
          s.limiter ? "van_albada" : "none", prec, s.outlet ? "true" : "false", judge ? "true" : "false");
  first_set = false;
  auto num = [](double x) { char t[40]; snprintf(t, sizeof t, std::isfinite(x) ? "%.6e" : "null", x); return std::string(t); };
  for (size_t i = 0; i < L.size(); i++) {
    fprintf(json, "%s\n    {\"n\": %d, \"converged\": %s, \"errors\": {", i ? "," : "", L[i].n, eq || L[i].ok ? "true" : "false");
    bool f = true;
    for (int v = 0; v < 5; v++) if (shown(v)) {
      const Err& e = L[i].e[v];
      fprintf(json, "%s\"%s\": {\"l1\": %s, \"l2\": %s, \"max\": %s}", f ? "" : ", ", eq ? EQN[v] : VAR[v], num(e.l1).c_str(), num(e.l2).c_str(), num(e.mx).c_str());
      f = false;
    }
    if (!eq && s.inc) fprintf(json, ", \"dp-mean\": {\"l1\": %s, \"l2\": %s, \"max\": %s}", num(L[i].level_free.l1).c_str(), num(L[i].level_free.l2).c_str(), num(L[i].level_free.mx).c_str());
    fprintf(json, "}}");
  }
  fprintf(json, "\n  ]}");
}

template <class T> static void solutions(const Setting& s, const std::vector<int>& sizes, bool judge) {
  std::vector<Level> L;
  for (int n : sizes) { Problem<T> p(s, n); L.push_back(p.solve(1e-6, 1500)); }
  report(s, "solution error", sizeof(T) == 4 ? "single" : "double", L, judge);
}

// Imbalance left when the exact state is put into every cell. Split into the convective part (viscosity zero)
// and the viscous part (difference between the runs with and without viscosity).
template <class T> static void truncation(Setting s, const std::vector<int>& sizes) {
  std::vector<Level> con, vis;
  for (int n : sizes) {
    Setting z = s; z.mu = 0;
    Problem<T> p(s, n), q(z, n);
    p.residual(); q.residual();
    Level a, b; a.n = b.n = n;
    q.residual_error(a.e);
    for (size_t c : p.in) { auto& x = p.s->res[c]; auto& y = q.s->res[c];
      x.c0 -= y.c0; x.mx -= y.mx; x.my -= y.my; x.mz -= y.mz; x.e -= y.e; }
    p.residual_error(b.e);
    con.push_back(a); vis.push_back(b);
  }
  const char* pr = sizeof(T) == 4 ? "single" : "double";
  Setting z = s; z.mu = 0;
  report(z, "truncation error of the convective flux", pr, con, false);
  report(s, "truncation error of the viscous flux", pr, vis, false);
}

// The steady answer must not depend on where the iteration starts.
static void other_start() {
  Setting s{false, true, true, 0.01, 0};
  Problem<double> a(s, 32), b(s, 32);
  Level A = a.solve(1e-10, 1500);
  for (size_t i = 0; i < b.in.size(); i++) {
    size_t c = b.in[i]; auto q = b.s->get(c); double t = (i * 7919 % 101) / 101.0 - 0.5;
    q.rho += 0.1 * t; q.u += 0.1 * t; q.w -= 0.1 * t; q.dp += 0.05 * t; b.s->put(c, q);
  }
  Level B = b.solve(1e-12, 1500);
  double d = 0; for (size_t c : a.in) for (int v = 0; v < 5; v++) d = std::max(d, std::fabs(a.s->q[v][c] - b.s->q[v][c]));
  bool ok = A.ok && B.ok && d < 1e-7;
  printf("\nStart from a disturbed state (10%% noise): %d steps, largest difference of the two answers %.1e  %s\n", B.iter, d, ok ? "ok" : "FAIL");
  failures += !ok;
}

int main(int argc, char** argv) {
  bool full = false; const char* path = nullptr;
  if (argc >= 9 && !std::strcmp(argv[1], "--one")) {
    Setting s{!std::strcmp(argv[2], "inc"), !std::strcmp(argv[3], "wavy"), argv[4][0] == '2', atof(argv[5]), !std::strcmp(argv[6], "albada")};
    std::vector<Level> L;
    for (int i = 8; i < argc; i++) { Problem<double> p(s, atoi(argv[i])); L.push_back(p.solve(atof(argv[7]), 20000)); }
    report(s, "solution error", "double", L, false);
    return 0;
  }
  for (int i = 1; i < argc; i++) {
    if (!std::strcmp(argv[i], "--full")) full = true;
    else if (!std::strcmp(argv[i], "--json") && i + 1 < argc) path = argv[++i];
    else { fprintf(stderr, "test_mms [--full] [--json FILE]\n"); return 2; }
  }
  if (path) { json = fopen(path, "w"); if (!json) { fprintf(stderr, "cannot write %s\n", path); return 2; } fprintf(json, "{\"kind\": \"order_of_accuracy\", \"limit\": %g, \"sets\": [", LIMIT); }
  auto t0 = std::chrono::steady_clock::now();
  const std::vector<int> n2{16, 32, 64, 128}, n3{8, 16, 32}, n3_judged{16, 32, 64};
  try {
    printf("=== 1. Truncation error: exact state in, imbalance out ===\n");
    for (bool inc : {false, true}) for (bool wavy : {false, true}) {
      truncation<double>({inc, wavy, true, 0.05, 0}, n2);
      truncation<double>({inc, wavy, false, 0.05, 0}, n3);
    }
    printf("\n=== 2. Solution error at steady state ===\n");
    other_start();
    // mu = 0.05: friction dominates. mu = 0.001: the convective flux dominates.
    for (bool inc : {false, true}) for (bool wavy : {false, true}) {
      for (double mu : {0.05, 0.001}) solutions<double>({inc, wavy, true, mu, 0}, n2, true);
      for (double mu : {0.05, 0.001})
        solutions<double>({inc, wavy, false, mu, 0}, !inc && !wavy && mu == 0.001 ? std::vector<int>{32, 64, 128} : n3_judged, true);
    }
    for (bool wavy : {false, true}) for (double mu : {0.05, 0.001}) {
      solutions<double>({true, wavy, true, mu, 0, true}, n2, true);
      solutions<double>({true, wavy, false, mu, 0, true}, n3_judged, true);
    }
    if (full) {
      printf("\n=== 3. For information: causes of low orders ===\n");
      for (bool inc : {false, true}) for (bool wavy : {false, true}) solutions<double>({inc, wavy, true, 0.0, 0}, n2, false);
      printf("\n=== 4. For information: limiter on, single precision ===\n");
      for (bool inc : {false, true}) solutions<double>({inc, true, true, 0.001, 1}, n2, false);
      for (bool inc : {false, true}) solutions<float>({inc, true, true, 0.001, 0}, {16, 32, 64, 128, 256}, false);
      solutions<double>({false, true, true, 0.001, 0}, {128, 256}, false);
      truncation<float>({false, true, true, 0.05, 0}, {16, 32, 64, 128, 256});
    }
  } catch (std::exception& e) { fprintf(stderr, "test_mms: %s\n", e.what()); return 1; }
  if (json) { fprintf(json, "\n]}\n"); fclose(json); }
  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  printf("\n%s: %d orders judged, lowest %.2f (limit %.1f), %d failure(s), %.0f s\n", failures ? "FAIL" : "PASS", judged, lowest, LIMIT, failures, sec);
  return failures ? 1 : 0;
}
