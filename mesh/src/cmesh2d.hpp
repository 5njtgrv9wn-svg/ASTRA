// Single-block C-mesh around a sharp-trailing-edge section. Used by gen2d.cpp.
//
// Method (near-orthogonal, no iteration):
//  1. w = sqrt(P - P0), with P0 just inside the nose, unwraps section + wake cut into a nearly flat
//     curve Im w = f(Re w). The map is conformal, so angles in w are the angles in the x-z plane.
//  2. Level curves eta = t + (Gaussian of width kSmooth*t applied to f)(xi). At t = 0 this is the wall;
//     the trailing-edge corner fades out over a distance equal to the height above it.
//  3. Each i line is integrated (RK4) as the orthogonal trajectory of those curves, plus a slow sideways
//     drift, zero at the wall, that fans the lines out towards the far field.
//  4. Points are placed on each line by PHYSICAL arc length, so wall spacing and growth are imposed exactly.
// All distributions are continuous functions of (i/ni, j/nj); every level samples the same functions.
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <stdexcept>
#include <vector>
#include "grid.hpp"
#include "remap2d.hpp"
#include "spacing.hpp"

namespace mesh {
using Cplx = std::complex<double>;  // x + i z

// A new section only has to supply this. point(u), u in [0,1]: upper trailing edge (u = 0) -> leading
// edge (u = u_le) -> lower trailing edge (u = 1), smooth in between, both ends the same point.
struct Section {
  std::function<Cplx(double)> point;
  double u_le = 0.5;
  double nose_radius = 0;   // of curvature at the leading edge
  bool symmetric = false;   // about z = 0: only the upper half is computed, the lower half is its mirror
};

struct CMeshSpec {
  int n_wake = 192, n_side = 192, nj = 192;  // cells on fine: each wake side, each airfoil side, normal
  double d_le = 1e-3, d_te = 1e-3;           // streamwise spacing at leading and trailing edge, fine
  double h = 0;                              // first cell height, fine
  double equal = 4;                          // equal cells at the wall, counted on fine
  double far = 500;                          // smallest far-field distance, chords
  double wake_h_length = 2;                  // first height on the cut grows as sqrt(1 + ((x - x_te)/this)^2)
  double corner_cells = 4;                   // trailing-edge turn of the i lines spread over about this many cells
  // Optional shock clustering: spacing shock_ds (fine level) for shock_x0 < x < shock_x1 on the upper surface.
  // Spacing at the leading and trailing edge is kept; the rest of the upper surface pays.
  double shock_ds = 0, shock_x0 = 0.45, shock_x1 = 0.65;
  double fan_d0 = 0.01;                      // spacing in xi of the outer boundary points at the nose line
};

class CMesh {
 public:
  CMesh(Section sec, CMeshSpec sp) : S(std::move(sec)), c(sp) {
    te = S.point(0); Cplx le = S.point(S.u_le);
    // P0 has the height of the trailing edge, so a horizontal wake cut maps onto Im w = 0 exactly.
    P0 = Cplx(le.real() + 0.5 * S.nose_radius, te.imag());
    T = std::sqrt(c.far);
    build_arc(); build_slope();
    w0 = c.corner_cells * c.d_te / (2 * std::sqrt(std::abs(te - P0)));
    double wake = c.far;  // cut length: spacing d_te at the trailing edge, growing as sinh
    kw = solve_sinh(c.d_te, wake, c.n_wake);
    D_airfoil = vinokur_parameter(c.d_le, c.d_te, arc_le, c.n_side);
    D_lower = vinokur_parameter(c.d_le, c.d_te, arc_total - arc_le, c.n_side);
    double xi_end = std::sqrt(te.real() + wake - P0.real());
    kf = solve_sinh(c.fan_d0, xi_end, c.n_wake + c.n_side);
    if (c.shock_ds > 0) build_shock();
  }

  int ni() const { return 2 * (c.n_wake + c.n_side); }

  // num/den = fine cells per cell of this level (1 or 3/2).
  Block generate(double step) const {
    auto count = [&](int n) {
      double m = n / step; int r = int(std::lround(m));
      if (std::abs(m - r) > 1e-9) throw std::runtime_error("cell count not divisible");
      return r;
    };
    int n = count(ni()), m = count(c.nj), nw = count(c.n_wake);
    Block b(n + 1, m + 1, 2);
    int last = S.symmetric ? n / 2 : n;
    for (int i = 0; i <= last; ++i) {
      std::vector<Cplx> q = line(i * step, m, step);
      if (S.symmetric && i == n / 2) for (auto& p : q) p = Cplx(p.real(), 0.0);
      for (int j = 0; j <= m; ++j) {
        b.at(i, j, 0) = {q[j].real(), 0, q[j].imag()};
        if (S.symmetric) b.at(n - i, j, 0) = {q[j].real(), 0, i == n / 2 ? 0.0 : -q[j].imag()};
      }
    }
    for (int i = 0; i <= nw; ++i) {  // one set of numbers for both sides of the cut
      if (S.symmetric) b.at(i, 0, 0).z = 0.0;
      b.at(n - i, 0, 0) = b.at(i, 0, 0);
    }
    for (int j = 0; j <= m; ++j)
      for (int i = 0; i <= n; ++i) { Vec3 v = b.at(i, j, 0); v.y = 1; b.at(i, j, 1) = v; }
    return b;
  }

 private:
  static constexpr double kSmooth = 0.7;
  static constexpr int kTab = 16384, kThin = 32;
  Section S; CMeshSpec c;
  Cplx te, P0;
  double w0 = 0;  // smoothing width at the wall, in w: spreads the trailing-edge turn over a few cells
  Remap shock;
  double T = 0, kw = 0, kf = 0, D_airfoil = 0, D_lower = 0;
  std::vector<double> arc; double arc_le = 0, arc_total = 0;       // arc length against u
  double xa = 0, xb = 0, ga = 0, gb = 0; std::vector<double> gs;   // f' = linear part + gs on [xa, xb]

  // k with (d0/k) sinh(k n) = L
  static double solve_sinh(double d0, double L, int n) {
    double lo = 1e-9, hi = 5;
    for (int it = 0; it < 200; ++it) { double k = 0.5 * (lo + hi); (d0 / k * std::sinh(k * n) < L ? lo : hi) = k; }
    return 0.5 * (lo + hi);
  }

  // Arc length by Gauss-Legendre on kArc panels; exact points come from S.point, never from the table.
  static constexpr int kArc = 4000;
  double speed(double u) const {
    double e = 1e-5, a = std::max(0.0, u - e), b = std::min(1.0, u + e);
    return std::abs(S.point(b) - S.point(a)) / (b - a);
  }
  double arc_piece(double a, double b) const {
    double m = 0.5 * (a + b), d = 0.5 * (b - a), g = std::sqrt(0.6);
    return d * (5 * speed(m - g * d) + 8 * speed(m) + 5 * speed(m + g * d)) / 9;
  }
  double arc_at(double u) const {
    int k = std::clamp(int(u * kArc), 0, kArc - 1);
    return arc[k] + arc_piece(double(k) / kArc, u);
  }
  void build_arc() {
    arc.assign(kArc + 1, 0.0);
    for (int k = 0; k < kArc; ++k) arc[k + 1] = arc[k] + arc_piece(double(k) / kArc, double(k + 1) / kArc);
    arc_total = arc[kArc]; arc_le = arc_at(S.u_le);
  }
  double u_of_arc(double s) const {
    double lo = 0, hi = 1;
    for (int it = 0; it < 60; ++it) { double m = 0.5 * (lo + hi); (arc_at(m) < s ? lo : hi) = m; }
    return 0.5 * (lo + hi);
  }

  double upper_arc(double k) const { return arc_le - vinokur_at(c.d_le, c.d_te, arc_le, D_airfoil, k / c.n_side); }
  void build_shock() {
    const int sub = 16, M = c.n_side * sub;
    std::vector<double> phi(M + 1), d(M + 1);
    for (int m = 0; m <= M; ++m) {
      double k = double(m) / sub, e = 1e-3, a = std::max(0.0, k - e), b = std::min(double(c.n_side), k + e);
      double x = S.point(u_of_arc(upper_arc(k))).real(), ds = (upper_arc(a) - upper_arc(b)) / (b - a);
      if (k <= 4 || k >= c.n_side - 4) phi[m] = d[m] = 1;
      else if (x > c.shock_x0 && x < c.shock_x1) { phi[m] = 1; d[m] = ds / c.shock_ds; }
    }
    shock = gentlest_remap(phi, d, c.n_side, sub);
  }

  // sqrt with the branch cut along the section and the wake: Im w > 0 around the nose; further aft Re w > 0 on the
  // upper and Re w < 0 on the lower side, also where a cambered lower side rises above the trailing edge (Im w < 0).
  Cplx unwrap(Cplx p, bool upper) const {
    Cplx w = std::sqrt(p - P0);
    if (std::abs(w.real()) > std::abs(w.imag()) ? (w.real() > 0) != upper : w.imag() < 0) w = -w;
    if (w.imag() == 0) w = Cplx(w.real(), 0.0);
    return w;
  }
  void build_slope() {
    const int N = 40000;
    std::vector<double> x(N + 1), g(N + 1);
    for (int k = 0; k <= N; ++k) {
      double u = double(k) / N, e = 1e-6;
      Cplx w = unwrap(S.point(u), u < S.u_le), d;
      if (k == 0) d = -3.0 * S.point(0) + 4.0 * S.point(e) - S.point(2 * e);
      else if (k == N) d = 3.0 * S.point(1) - 4.0 * S.point(1 - e) + S.point(1 - 2 * e);
      else d = S.point(u + e) - S.point(u - e);
      d /= w;
      x[N - k] = w.real(); g[N - k] = d.imag() / d.real();
    }
    for (int k = 0; k < N; ++k) if (!(x[k + 1] > x[k])) throw std::runtime_error("section is not single valued after unwrapping");
    xa = x[0]; xb = x[N]; ga = g[0]; gb = g[N];
    gs.assign(kTab + 1, 0.0);
    for (int q = 1, k = 0; q < kTab; ++q) {
      double X = xa + (xb - xa) * q / kTab;
      while (x[k + 1] < X) ++k;
      double r = (X - x[k]) / (x[k + 1] - x[k]);
      gs[q] = g[k] + r * (g[k + 1] - g[k]) - (ga + (gb - ga) * q / kTab);
    }
  }

  // Slope of the level curve with smoothing width s at xi, and its xi-derivative times s.
  void slope(double xi, double s, double& F, double& sFx) const {
    const double rt = 1 / std::sqrt(2 * M_PI), m = (gb - ga) / (xb - xa), g0 = ga + m * (xi - xa);
    if (s <= 1e-14) {  // the wall itself: mean of both sides at a corner
      double in = 0;
      if (xi >= xa && xi <= xb) in = (std::abs(xi - xa) < 1e-12 || std::abs(xi - xb) < 1e-12 ? 0.5 : 1) * (g0 + table(xi));
      F = in; sFx = 0; return;
    }
    // linear part on [xa, xb], zero outside: closed form
    double a = (xa - xi) / s, b = (xb - xi) / s;
    double Ea = std::exp(-0.5 * a * a) * rt, Eb = std::exp(-0.5 * b * b) * rt;
    double I = 0.5 * (std::erf(b / M_SQRT2) - std::erf(a / M_SQRT2));
    F = g0 * I + m * s * (Ea - Eb);
    sFx = ga * Ea - gb * Eb + m * s * I;
    // smooth remainder: trapezoidal rule, on a stencil for small s and on the table for large s
    double f = 0, d = 0;
    if (s < 0.05) {
      const int M = 15; const double q = 0.3;
      for (int k = -M; k <= M; ++k) { double v = k * q, w = std::exp(-0.5 * v * v) * rt * q, t = table(xi + s * v); f += w * t; d += w * v * t; }
    } else {
      double dx = (xb - xa) / kTab * kThin;
      for (int k = kThin; k < kTab; k += kThin) {
        double v = (xa + (xb - xa) * k / kTab - xi) / s, w = std::exp(-0.5 * v * v) * rt * dx / s * gs[k];
        f += w; d += w * v;
      }
    }
    F += f; sFx += d;
  }
  double table(double xi) const {
    double r = (xi - xa) / (xb - xa) * kTab;
    if (!(r > 0) || r >= kTab) return 0;
    int k = int(r); return gs[k] + (r - k) * (gs[k + 1] - gs[k]);
  }

  struct State { double xi, eta, t; };
  // Derivatives with respect to t; returns physical arc length per unit t.
  double rates(const State& q, double fan, State& d) const {
    double F, G, w = std::hypot(kSmooth * q.t, w0); slope(q.xi, w, F, G);
    double Ft = kSmooth * kSmooth * q.t / w * G, drift = fan * 2 * q.t / (T * T);
    // move along the normal (-F, 1) of the level curve, then sideways along it (1, F)
    double e = (1 + Ft) / (1 + F * F);
    d.xi = -F * e + drift; d.eta = e + F * drift; d.t = 1;
    return 2 * std::hypot(q.xi, q.eta) * std::hypot(d.xi, d.eta);
  }
  template <class R> static State rk4(const State& q, double ds, R rate) {
    auto add = [](const State& a, const State& b, double f) { return State{a.xi + f * b.xi, a.eta + f * b.eta, a.t + f * b.t}; };
    State a = rate(q), b = rate(add(q, a, ds / 2)), e = rate(add(q, b, ds / 2)), f = rate(add(q, e, ds));
    return {q.xi + ds / 6 * (a.xi + 2 * b.xi + 2 * e.xi + f.xi), q.eta + ds / 6 * (a.eta + 2 * b.eta + 2 * e.eta + f.eta),
            q.t + ds / 6 * (a.t + 2 * b.t + 2 * e.t + f.t)};
  }

  // Physical length of a line up to t = T, by Simpson along RK4 steps.
  double length(State q, double fan) const {
    const int N = 800; const double t0 = 1e-5, tau = std::log1p(T / t0) / N;
    double L = 0; State d;
    for (int k = 0; k < N; ++k) {
      double t1 = t0 * std::expm1(k * tau), tm = t0 * std::expm1((k + 0.5) * tau), t2 = t0 * std::expm1((k + 1) * tau);
      auto rate = [&](const State& s) { State r; rates(s, fan, r); return r; };
      double a = rates(q, fan, d);
      State m = rk4(q, tm - t1, rate), e = rk4(m, t2 - tm, rate);
      double b = rates(m, fan, d), g = rates(e, fan, d);
      // Simpson in tau, where t = t0 (exp(tau) - 1)
      L += tau / 6 * (a * (t1 + t0) + 4 * b * (tm + t0) + g * (t2 + t0));
      q = e;
    }
    return L;
  }

  // The i line at fine index fi (may be fractional), with m cells of `step` fine cells each.
  std::vector<Cplx> line(double fi, int m, double step) const {
    const double N = ni(), half = N / 2;
    bool upper = fi <= half;
    double k = std::abs(half - fi);  // fine cells from the leading edge
    if (upper && c.shock_ds > 0 && k < c.n_side) k = shock.at(k);
    Cplx p; double h = c.h;
    if (k > c.n_side) {
      double dx = k >= half ? c.far : c.d_te / kw * std::sinh(kw * (k - c.n_side));
      p = Cplx(te.real() + dx, te.imag());
      h *= std::hypot(1.0, dx / c.wake_h_length);
    } else if (k == c.n_side) p = te;
    else if (k == 0) p = S.point(S.u_le);
    else {
      double t = k / c.n_side;
      double s = upper ? upper_arc(k)
                       : arc_le + vinokur_at(c.d_le, c.d_te, arc_total - arc_le, D_lower, t);
      p = S.point(u_of_arc(s));
    }
    Cplx w = unwrap(p, upper);
    if (S.symmetric && k == 0) w = Cplx(0.0, w.imag());
    double out = c.fan_d0 / kf * std::sinh(kf * k) * (upper ? 1 : -1);
    double fan = k == 0 && S.symmetric ? 0 : out - w.real();
    State q{w.real(), w.imag(), 0};
    double L = length(q, 0);  // of the line without fan: smooth in space, so j lines do not kink
    StretchToWall sp(h, L, c.nj, c.equal);
    std::vector<Cplx> r(m + 1);
    r[0] = p;
    auto rate = [&](const State& s) { State d; double v = rates(s, fan, d); return State{d.xi / v, d.eta / v, d.t / v}; };
    const int sub = 6;
    double s0 = 0;
    for (int j = 1; j <= m; ++j) {
      for (int a = 1; a <= sub; ++a) {
        double s1 = sp.at((j - 1 + double(a) / sub) * step);
        q = rk4(q, s1 - s0, rate); s0 = s1;
      }
      r[j] = P0 + Cplx(q.xi * q.xi - q.eta * q.eta, 2 * q.xi * q.eta);
    }
    return r;
  }
};
}  // namespace mesh
