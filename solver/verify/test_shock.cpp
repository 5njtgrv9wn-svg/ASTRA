// Shock capturing of every flux and limiter on Sod's shock tube, whose exact solution is known. 1-D, explicit, 200 cells.
//   test_shock [FILE.csv]      the file receives the density of every scheme for a figure
// Judged: conservation; the shock within half a cell of its exact place; no value outside the exact range by more than 2% of the
// jump; the error falls on a finer mesh. The runs without limiter are listed for comparison and not judged.
#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>
#include "../core/case.h"
#include "../core/point.h"

struct State { double r, u, p; };
// Exact solution at x/t = s for the two states of Sod: a rarefaction to the left, contact and shock to the right.
static State exact(State L, State R, double s, double* xs = nullptr) {
  const double g = 1.4;
  double cl = std::sqrt(g * L.p / L.r), cr = std::sqrt(g * R.p / R.r), lo = R.p, hi = L.p;
  auto ul = [&](double p) { return L.u + 2 * cl / (g - 1) * (1 - std::pow(p / L.p, (g - 1) / (2 * g))); };
  auto ur = [&](double p) { double a = 2 / ((g + 1) * R.r), b = (g - 1) / (g + 1) * R.p; return R.u + (p - R.p) * std::sqrt(a / (p + b)); };
  for (int i = 0; i < 200; i++) { double m = 0.5 * (lo + hi); (ul(m) > ur(m) ? lo : hi) = m; }
  double p = 0.5 * (lo + hi), u = ur(p), x = p / R.p, k = (g - 1) / (g + 1);
  double sh = R.u + cr * std::sqrt((g + 1) / (2 * g) * x + (g - 1) / (2 * g)), rl = L.r * std::pow(p / L.p, 1 / g), rr = R.r * (x + k) / (k * x + 1);
  if (xs) *xs = sh;
  if (s > sh) return R;
  if (s > u) return {rr, u, p};
  double tail = u - std::sqrt(g * p / rl);
  if (s > tail) return {rl, u, p};
  if (s < L.u - cl) return L;
  double c = 2 / (g + 1) * (cl + (g - 1) / 2 * (L.u - s)), r = L.r * std::pow(c / cl, 2 / (g - 1));
  return {r, 2 / (g + 1) * (cl + (g - 1) / 2 * L.u + s), L.p * std::pow(c / cl, 2 * g / (g - 1))};
}

struct Result { double err, over, mass, shift, width; std::vector<double> r; };
static Result tube(int flux, int lim, int n) {
  Params<double> P{};
  P.gamma = 1.4; P.p_inf = 1 / 1.4; P.entropy_fix = 0.05; P.flux = flux; P.limiter = lim; P.mach = 0.3;
  const State L{1, 0, 1}, R{0.125, 0, 0.1};
  const double h = 1.0 / n, T = 0.2;
  Vec3<double> ex{1, 0, 0};
  typedef std::vector<Prim<double>> V;
  V q(size_t(n) + 4);
  for (int i = 0; i < n + 4; i++) { State s = (i - 2 + 0.5) * h < 0.5 ? L : R; q[size_t(i)] = {s.r, s.u, 0, 0, s.p - P.p_inf, 0, 0}; }
  auto step = [&](const V& a, double dt) {
    V b = a; std::vector<Flux5<double>> f(size_t(n) + 1);
    for (int i = 0; i <= n; i++) {
      const Prim<double>* c = &a[size_t(i)];                 // cells i-2 .. i+1 round face i
      auto at = [&](int m, int side, int first) {
        auto v = [&](double Prim<double>::*x) { return muscl(c[first].*x, c[first + 1].*x, c[first + 2].*x, side, P); };
        Prim<double> z{v(&Prim<double>::rho), v(&Prim<double>::u), 0, 0, v(&Prim<double>::dp), 0, 0};
        return z.rho > 0 && P.p_inf + z.dp > 0 ? z : c[m];
      };
      f[size_t(i)] = upwind_flux(at(1, 1, 0), at(2, -1, 1), ex, 1.0, P);
    }
    for (int i = 0; i < n; i++) {
      Prim<double> s = a[size_t(i) + 2]; auto &l = f[size_t(i)], &r = f[size_t(i) + 1];
      double E = (P.p_inf + s.dp) / 0.4 + 0.5 * s.rho * s.u * s.u - dt / h * (r.e - l.e), m = s.rho * s.u - dt / h * (r.mx - l.mx);
      double rho = s.rho - dt / h * (r.c0 - l.c0);
      b[size_t(i) + 2] = {rho, m / rho, 0, 0, 0.4 * (E - 0.5 * m * m / rho) - P.p_inf, 0, 0};
    }
    return b;
  };
  int steps = int(std::ceil(T / (0.3 * h / 2.2)));
  double dt = T / steps;
  auto mix = [&](const V& a, const V& b, double w) {          // conserved variables: w a + (1 - w) b
    V o = a;
    for (size_t i = 0; i < a.size(); i++) {
      double r = w * a[i].rho + (1 - w) * b[i].rho, m = w * a[i].rho * a[i].u + (1 - w) * b[i].rho * b[i].u;
      auto E = [&](Prim<double> s) { return (P.p_inf + s.dp) / 0.4 + 0.5 * s.rho * s.u * s.u; };
      o[i] = {r, m / r, 0, 0, 0.4 * (w * E(a[i]) + (1 - w) * E(b[i]) - 0.5 * m * m / r) - P.p_inf, 0, 0};
    }
    return o;
  };
  for (int k = 0; k < steps; k++) { V a = step(q, dt), b = mix(q, step(a, dt), 0.75); q = mix(q, step(b, dt), 1.0 / 3); }   // SSP Runge-Kutta 3
  Result o{};
  double xs, mass = 0; exact(L, R, 0, &xs);
  xs = 0.5 + xs * T;
  for (int i = 0; i < n; i++) {
    double r = q[size_t(i) + 2].rho, t = 0;
    for (int k = 0; k < 20; k++) t += exact(L, R, ((i + (k + 0.5) / 20) * h - 0.5) / T).r / 20;    // cell average
    o.err += std::fabs(r - t) * h; o.over = std::max({o.over, r - 1, 0.125 - r}); mass += r * h; o.r.push_back(r);
  }
  o.mass = std::fabs(mass - 0.5625);
  // Behind the shock the density is 0.2656; its place is where half of that jump is passed, its width the cells between 5% and 95%.
  double a = 0.125, b = exact(L, R, (xs - 0.5) / T - 1e-9).r;
  int i = n - 1; while (o.r[size_t(i)] < 0.5 * (a + b)) i--;
  double f = (o.r[size_t(i)] - 0.5 * (a + b)) / (o.r[size_t(i)] - o.r[size_t(i) + 1]);
  o.shift = ((i + 0.5 + f) * h - xs) / h;
  for (int k = 0; k < n; k++) o.width += (k + 0.5) * h > xs - 6 * h && o.r[size_t(k)] > a + 0.05 * (b - a) && o.r[size_t(k)] < a + 0.95 * (b - a);
  // Overshoot of the plateau between contact and shock.
  for (int k = 0; k < n; k++) { double x = (k + 0.5) * h; if (x > xs - 0.1 && x < xs) o.over = std::max(o.over, (o.r[size_t(k)] - b)); }
  return o;
}

int main(int argc, char** argv) {
  int bad = 0;
  std::vector<std::pair<std::string, std::vector<double>>> all;
  printf("Sod's shock tube, 200 cells: density\n%-6s %-11s %10s %7s %12s %12s %8s\n", "flux", "limiter", "L1 error", "order", "overshoot", "shock off by", "width");
  for (size_t f = 0; f < FLUXES.size(); f++) for (size_t l = 0; l < LIMITERS.size(); l++) {
    Result a = tube(int(f), int(l), 200), b = tube(int(f), int(l), 400);
    double order = std::log2(a.err / b.err);
    bool ok = a.mass < 1e-12 && std::fabs(a.shift) < 0.5 && a.over < 0.02 * 0.1406 && order > 0.6;
    if (l && !ok) bad++;
    printf("%-6s %-11s %10.5f %7.2f %11.2f%% %6.2f cells %2.0f cells  %s\n", FLUXES[f], LIMITERS[l], a.err, order, 100 * a.over / 0.1406, a.shift, a.width,
           l == 0 ? "not judged" : ok ? "ok" : "FAIL");
    all.push_back({std::string(FLUXES[f]) + "/" + LIMITERS[l], a.r});
  }
  if (argc > 1) {
    FILE* o = fopen(argv[1], "w");
    if (!o) { fprintf(stderr, "cannot write %s\n", argv[1]); return 2; }
    fprintf(o, "x,exact"); for (auto& a : all) fprintf(o, ",%s", a.first.c_str());
    for (int i = 0; i < 200; i++) {
      double x = (i + 0.5) / 200;
      fprintf(o, "\n%.4f,%.6f", x, exact({1, 0, 1}, {0.125, 0, 0.1}, (x - 0.5) / 0.2).r);
      for (auto& a : all) fprintf(o, ",%.6f", a.second[size_t(i)]);
    }
    fprintf(o, "\n"); fclose(o);
  }
  printf("test_shock: %d failure(s)\n", bad);
  return bad != 0;
}
