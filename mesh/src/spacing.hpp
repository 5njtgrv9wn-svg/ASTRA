// One-dimensional point distributions on [0, L]; every function returns n+1 points.
#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>

namespace mesh {
// Ratio r with h (r^n - 1)/(r - 1) = L.
inline double geometric_ratio(double h, double L, int n) {
  auto sum = [&](double r) { return std::abs(r - 1) < 1e-12 ? h * n : h * std::expm1(n * std::log(r)) / (r - 1); };
  double lo = 0.2, hi = 5.0;
  if (sum(lo) > L || sum(hi) < L) throw std::runtime_error("geometric_ratio: no solution");
  for (int it = 0; it < 200; ++it) { double m = 0.5 * (lo + hi); (sum(m) < L ? lo : hi) = m; }
  return 0.5 * (lo + hi);
}

// First cell h, constant growth, `equal` equal cells at the start.
inline std::vector<double> geometric(double h, double L, int n, int equal = 1) {
  int e = equal - 1;
  double r = geometric_ratio(h, L - e * h, n - e), d = h;
  std::vector<double> s(n + 1, 0.0);
  for (int i = 1; i <= n; ++i) { s[i] = s[i - 1] + d; if (i > e) d *= r; }
  s[n] = L;
  return s;
}

// Vinokur two-sided stretching: spacing close to d0 at 0 and d1 at L.
inline std::vector<double> vinokur(double d0, double d1, double L, int n) {
  double A = std::sqrt(d1 / d0), B = L / (n * std::sqrt(d0 * d1));
  std::vector<double> s(n + 1);
  auto solve = [&](auto f, double hi) {  // f increasing or decreasing from f(0) = 1
    double lo = 1e-9; bool up = f(hi) > f(lo);
    for (int it = 0; it < 200; ++it) { double m = 0.5 * (lo + hi); ((f(m) < B) == up ? lo : hi) = m; }
    return 0.5 * (lo + hi);
  };
  double D = 0; int kind = 0;
  if (B > 1 + 1e-6) { kind = 1; D = solve([](double d) { return std::sinh(d) / d; }, 100.0); }
  else if (B < 1 - 1e-6) { kind = -1; D = solve([](double d) { return std::sin(d) / d; }, M_PI - 1e-9); }
  for (int i = 0; i <= n; ++i) {
    double t = double(i) / n, u = t;
    if (kind == 1) u = 0.5 * (1 + std::tanh(D * (t - 0.5)) / std::tanh(D / 2));
    if (kind == -1) u = 0.5 * (1 + std::tan(D * (t - 0.5)) / std::tan(D / 2));
    s[i] = L * u / (A + (1 - A) * u);
  }
  s[0] = 0; s[n] = L;
  return s;
}

// Continuous forms, so that several mesh levels can sample one distribution at fractional indices.

// Signed stretching parameter of vinokur(): > 0 tanh branch, < 0 tan branch, 0 none.
inline double vinokur_parameter(double d0, double d1, double L, int n) {
  double B = L / (n * std::sqrt(d0 * d1));
  bool up = B > 1;
  if (std::abs(B - 1) < 1e-6) return 0;
  double lo = 1e-9, hi = up ? 100.0 : M_PI - 1e-9;
  for (int it = 0; it < 200; ++it) {
    double m = 0.5 * (lo + hi), f = (up ? std::sinh(m) : std::sin(m)) / m;
    ((f < B) == up ? lo : hi) = m;
  }
  return up ? lo : -lo;
}
// The vinokur() distribution at t = i/n in [0, 1], with D from vinokur_parameter().
inline double vinokur_at(double d0, double d1, double L, double D, double t) {
  double A = std::sqrt(d1 / d0), u = t;
  if (D > 0) u = 0.5 * (1 + std::tanh(D * (t - 0.5)) / std::tanh(D / 2));
  if (D < 0) u = 0.5 * (1 + std::tan(D * (t - 0.5)) / std::tan(D / 2));
  return L * u / (A + (1 - A) * u);
}

// Spacing h for the first `equal` cells, then exponential growth reaching L after n cells.
struct StretchToWall {
  double h, e, k;
  StretchToWall(double h_, double L, double n, double equal) : h(h_), e(equal), k(0) {
    double m = n - e, R = L / h - e, lo = 1e-9, hi = 2;
    if (R <= m) throw std::runtime_error("StretchToWall: L too short");
    for (int it = 0; it < 200; ++it) { k = 0.5 * (lo + hi); (std::expm1(k * m) / k < R ? lo : hi) = k; }
  }
  double at(double x) const { return x <= e ? h * x : h * (e + std::expm1(k * (x - e)) / k); }
};
}  // namespace mesh
