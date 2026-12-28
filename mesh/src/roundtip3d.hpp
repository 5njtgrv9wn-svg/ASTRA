// Wing with a round tip cap (ONERA M6), geometry from the model team's B-spline file.
//
// Topology (4 blocks, C-H with a filled tip, as for the flat stand-in in gen3d.cpp):
//   1 main   C around the section, from the symmetry plane past the tip to the far field.
//            i: outflow, upper wake, upper surface, nose, lower surface, lower wake; j: away from the wall; k: +y.
//   2 ring, 3 inner, 4 kite   stand on the cap (wall at jmin) and fill the hole that block 1 leaves beyond the tip.
// No edge is collapsed. The wall is smooth across the rim (the joint of wing and cap), so three blocks share 180 degrees
// there: the face k = tip leans inboard and the sheet between block 1 and the cap blocks leans outboard, 30 degrees each.
// Both turn straight within about the local radius L. Beyond that the hole opens like a cone, and the cells along the
// sheet grow with the distance s from the cap; that keeps them thick compared with the bending of the sheet.
#pragma once
#include <functional>
#include <thread>

#include "../../model/shape.hpp"
#include "dist3d.hpp"
#include "march3d.hpp"
#include "spacing.hpp"
#include "tools3d.hpp"

namespace mesh::roundtip {
using Vec = std::vector<double>;

// ---- cells per level ----
// nj and kout are the layers leaving the wing and the cap. They are chosen apart from the surface counts, because the
// growth limit of 1.2 fixes how many layers are needed whatever the surface spacing is. Fast growth outside the boundary
// layer costs accuracy as well (2-D tests at Mach 0.8), so more layers are better; kout on fine is held down by the 5 M limit.
struct Size { int wake, side, kin, ring, half, nj, kout; double h; };
struct Level { const char* name; Size n; };
constexpr Size kFine = {36, 126, 48, 24, 12, 96, 90, 2.0e-6};    // the point distributions are designed on this one
constexpr Level kLevels[] = {
  // name     wake side kin ring half  nj kout  first cell
  {"coarse", {18,  63,  24, 12,  6,   80, 80,  4.0e-6}},
  {"medium", {24,  84,  32, 16,  8,   88, 88,  3.0e-6}},
  {"fine",   kFine},
  {"trial",  {15,  57,  12, 12,  6,   72, 72,  4.0e-6}},         // for development: under 1 million cells, not for use
};

// ---- shape constants ----
constexpr double kGrow = 1.18, kGrowTo = 0.035;   // growth ratio at the wall, kept up to this distance (root chords)
constexpr double kGrowCap = 1.165;                // the same on the cap, lower because the lines bend there and add up to 0.025
constexpr double kTe = 3.0e-5;                    // streamwise cell at the trailing edge, fraction of the arc
constexpr double kLean = 30 * M_PI / 180;         // lean of the two sheets at the rim
constexpr double kOpen = 0.25, kSpread = 0.35;    // opening of the hole per unit s: thickness, and length on either side
constexpr double kSlide = 0.15;                  // distance at which the nodes of the hole curve have half left their places on the rim
constexpr double kSheetCell = 0.014;               // growth of the first cell outside the sheet per unit s
constexpr double kRimCell = 0.014;                // growth of the first cell inside the sheet per unit s

inline P2 mix(P2 p, P2 q, double t) { return {p.x + t * (q.x - p.x), p.z + t * (q.z - p.z)}; }
inline Vec3 V3(const shape::Vec3& p) { return {p[0], p[1], p[2]}; }
inline Vec3 add(const Vec3& a, double s, const Vec3& b) { return {a.x + s * b.x, a.y + s * b.y, a.z + s * b.z}; }

template <class F> void parallel(int n, F f) {
  const int nt = 4; std::vector<std::thread> T;
  for (int t = 0; t < nt; ++t) T.emplace_back([=, &f] { for (int k = t; k < n; k += nt) f(k); });
  for (auto& t : T) t.join();
}

// First cells h (five equal), then ratio kGrow up to the distance kGrowTo, then a constant ratio that reaches L.
inline Vec wall_normal(double h, double L, int n, double r1 = kGrow) {
  const double n1 = 5 + std::log1p(std::max(0.0, kGrowTo - 5 * h) * (r1 - 1) / h) / std::log(r1);
  Vec s(n + 1);
  auto fill = [&](double r2) {
    double d = h; s[0] = 0;
    for (int i = 1; i <= n; ++i) {
      s[i] = s[i - 1] + d;
      if (i >= 5) d *= r1 + (r2 - r1) * std::clamp((i - n1) / 8.0, 0.0, 1.0);
    }
    return s[n];
  };
  double lo = 0.5, hi = 4;
  for (int it = 0; it < 80; ++it) { double m = 0.5 * (lo + hi); (fill(m) < L ? lo : hi) = m; }
  fill(hi); s[n] = L;
  return s;
}

// Upper half of the wing section at span parameter v by U = 2u - 1 (0 nose, 1 trailing edge), with arc length.
struct Arc {
  const shape::Surface* w; double v; Vec l;
  static constexpr int M = 1500;
  double speed(double U) const { shape::Vec3 a; w->point(0.5 + 0.5 * U, v, &a); return 0.5 * std::hypot(a[0], a[2]); }
  double piece(double a, double b) const {        // Gauss, 3 points
    double c = 0.5 * (a + b), h = 0.5 * (b - a), g = std::sqrt(0.6);
    return h * (5 * speed(c - g * h) + 8 * speed(c) + 5 * speed(c + g * h)) / 9;
  }
  Arc(const shape::Surface& s, double v_) : w(&s), v(v_), l(M + 1) { for (int q = 1; q <= M; ++q) l[q] = l[q - 1] + piece((q - 1.) / M, double(q) / M); }
  double at(double U) const { int q = std::clamp(int(U * M), 0, M - 1); return l[q] + piece(double(q) / M, U); }
  double inverse(double t) const {                // U at arc length t from the nose
    if (t <= 0) return 0;
    if (t >= l[M]) return 1;
    double U = (std::upper_bound(l.begin(), l.end(), t) - l.begin() - 0.5) / M;
    for (int it = 0; it < 12; ++it) { double d = (t - at(U)) / speed(U); U = std::clamp(U + d, 0.0, 1.0); if (std::abs(d) < 1e-16) break; }
    return U;
  }
};

// Cap parameter v (0 to 1) for the angle th from the rim (0 to 90 degrees as 0 to pi/2) on the upper or lower side:
// the model's cap is a half circle of two rational quadratic quarters.
inline double cap_v(double th, bool up) {
  auto quarter = [](double a) {                   // a from 0 to pi/4
    double T = std::tan(a), B = std::sqrt(2.0) * (1 - T), k = 2 * T / (B + std::sqrt(B * B + 4 * T));
    return k / (1 + k);
  };
  double tau = th <= 0 ? 0 : th >= M_PI / 2 ? 1 : th <= M_PI / 4 ? quarter(th) : 1 - quarter(M_PI / 2 - th);
  return up ? 1 - 0.5 * tau : 0.5 * tau;
}

// ---- shocks on the upper surface, for the case onera_m6_shock ----
// Places read from the pressure of the fine stage 3 run (runs/onera_m6/fine/gpu_a355), x as a fraction of the local chord.
// The rear shock is kept fine over a band reaching farther forward than aft, because the tunnel has it up to 0.05 chord ahead
// of the computed place and a change of scheme or turbulence model moves it that way.
struct ShockLine { std::vector<double> eta, x; double at(double v) const {
  size_t q = 1; while (q + 1 < eta.size() && eta[q] < v) ++q;
  double f = std::clamp((v - eta[q - 1]) / (eta[q] - eta[q - 1]), 0.0, 1.0); return x[q - 1] + f * (x[q] - x[q - 1]); } };
inline const ShockLine kRear{{0, 0.10, 0.20, 0.33, 0.46, 0.55, 0.63, 0.72, 0.81, 0.89, 0.95, 1}, {0.675, 0.65, 0.621, 0.584, 0.54, 0.51, 0.477, 0.43, 0.365, 0.285, 0.228, 0.198}};
inline const ShockLine kFront{{0.20, 0.33, 0.46, 0.59, 0.68, 0.765, 0.81, 0.89}, {0.062, 0.089, 0.125, 0.171, 0.207, 0.25, 0.28, 0.275}};
struct ShockSize { double rear = 0.0042, front = 0.0075, ahead = 0.045, behind = 0.02, side = 0.015; };   // cells and half widths, chords

struct Builder {
  shape::Geometry geo; const shape::Surface &wing, &cap;
  Size S; std::string level;
  double tip, far; int a, nx, nr, m, nring, ni, nj, K, nk, side, wake;
  Vec sc, scf;                                    // arc fractions from the nose, near the wall (at the tip) and far away
  bool shocks;                                    // gather cells at the shocks
  Vec s;                                          // distance of the shells from the cap, k = K ..
  Vec y;                                          // span stations on the wing
  std::unique_ptr<Arc> rim;

  // Arc fractions of the nodes at span fraction v. The largest cell H is solved for, so a finer band makes the rest coarser.
  Vec streamwise(double v) const {
    auto base = [](double t, double H) {
      double shock = 1 - 0.5 * smooth01((t - 0.06) / 0.1) * smooth01((0.75 - t) / 0.15);
      return std::min({0.00093 + 0.15 * t, kTe + 0.21 * (1 - t), H * shock});
    };
    if (!shocks) return resample(by_size(base, 1, kFine.side, kTe), side);
    Arc arc(wing, v); const double x0 = wing.point(0.5, v)[0], c = wing.point(1, v)[0] - x0, L = arc.l.back();
    auto frac = [&](double x) { double lo = 0, hi = 1; for (int it = 0; it < 50; ++it) { double m = 0.5 * (lo + hi); (wing.point(0.5 + 0.5 * m, v)[0] - x0 < x * c ? lo : hi) = m; } return arc.at(lo) / L; };
    // The lines are averaged over the span, so that the bands bend smoothly.
    auto smooth = [&](const ShockLine& l) { double a = 0, b = 0; for (int q = -8; q <= 8; ++q) { double w = std::exp(-q * q / 16.0); a += w * l.at(v + 0.01 * q); b += w; } return a / b; };
    const ShockSize z; const double xr = smooth(kRear), xf = smooth(kFront), join = smooth01((v - 0.80) / 0.08);
    const double r0 = frac(xr - z.ahead), r1 = frac(xr + z.behind), f0 = frac(std::max(0.0, xf - z.side)), f1 = frac(xf + z.side);
    auto away = [](double t, double a, double b) { return std::max({0.0, a - t, t - b}); };
    // Outside a band the cells may grow by about 18% from one to the next.
    return resample(by_size([&](double t, double H) {
      double rear = z.rear + 0.18 * away(t, r0, r1), front = z.front + 0.18 * away(t, f0, f1) + 0.03 * join;
      return std::min({0.00093 + 0.15 * t, kTe + 0.21 * (1 - t), H, rear, front});
    }, 1, kFine.side, kTe), side);
  }

  Builder(const std::string& file, const std::string& lev, bool at_shocks = false)
      : geo(shape::load(file)), wing(geo.surfaces.at("wing")), cap(geo.surfaces.at("wing_tip")), level(lev), shocks(at_shocks) {
    bool ok = false;
    for (auto& l : kLevels) if (level == l.name) { S = l.n; ok = true; }
    if (!ok) throw std::runtime_error("unknown level " + level);
    tip = wing.point(0.5, 1)[1]; far = 100 * tip;
    side = S.side; wake = S.wake; a = S.ring + S.half; nr = S.ring; m = 2 * S.half; nx = side - a - S.half; nring = 2 * (side - a);
    ni = 2 * (side + wake) + 1; nj = S.nj + 1; K = S.kin; nk = S.kin + S.kout + 1;
    sc = streamwise(1);
    scf = resample(by_size([](double t, double H) { return std::min(0.004 + 0.2 * (1 - t), H); }, 1, kFine.side, 1e-3), side);
    y = resample(by_size([&](double t, double H) { return std::min(0.85 * kFine.h + 0.38 * (tip - t), H); }, tip, kFine.kin, kFine.h), K);
    y[0] = 0; y[K] = tip;
    s = wall_normal(S.h, far, S.kout, kGrowCap);
    rim = std::make_unique<Arc>(wing, 1.0);
    make_rim();
  }

  // ---- the rim, densely sampled, and the hole curve H at every distance s ----
  static constexpr int D = 3000;
  struct Rim { double U, l, T, L; P2 e, nrm; Vec3 d; };        // place, arc, half thickness, turning radius, section normal, sheet direction
  std::vector<Rim> R;
  double ltot, r_nose; P2 centre;
  // Direction of the mesh line at a point of the cap: the wall normal, tilted outboard near the rim. t: depth, 0 rim, 1 middle.
  static Vec3 direction(const Vec3& n, double t) {
    Vec3 b{-n.y * n.x, 1 - n.y * n.y, -n.y * n.z}; double q = norm(b);
    return q < 1e-9 ? n : add(n, std::tan(kLean) * (1 - t) * (1 - t) / q, b);
  }
  double radius(double l, double T) const { return std::sqrt(T * T + r_nose * r_nose * std::exp(-std::pow(l / r_nose, 2))); }
  Rim rim_at(double U) const {
    Rim r; r.U = U; r.l = rim->at(U);
    shape::Vec3 su, p = wing.point(0.5 + 0.5 * U, 1, &su); double q = std::hypot(su[0], su[2]);
    r.e = {p[0], p[2]}; r.nrm = {-su[2] / q, su[0] / q}; r.T = std::max(0.0, p[2]); r.L = radius(r.l, r.T);
    r.d = direction(V3(cap.normal(U, 1)), 0);      // the cap's own normal: the two differ by up to 1 degree at the rim
    if (U == 0) { r.nrm = {-1, 0}; r.d.z = 0; r.e.z = 0; r.T = 0; }
    if (U == 1) { r.e.z = 0; r.T = 0; r.L = 0; }
    return r;
  }
  void make_rim() {
    ltot = rim->l.back();
    shape::Vec3 p = wing.point(0.505, 1), o = wing.point(0.5, 1);
    r_nose = (p[2] * p[2]) / (2 * (p[0] - o[0]));
    centre = {o[0] + 0.55 * (wing.point(1, 1)[0] - o[0]), 0};
    for (int q = 0; q <= D; ++q) { double f = double(q) / D; R.push_back(rim_at(f * f * (2 - f))); }   // denser at the nose
    R.back() = rim_at(1);
  }
  static double w_near(double sL) { return sL * sL / (1 + sL * sL); }
  // Hole curve at distance s: near the wall the rim moved along d, farther out an opened, longer section.
  Vec3 hole(const Rim& r, double s) const {
    double w = r.L > 0 ? w_near(s / r.L) : 1, from_te = ltot - r.l;
    if (s == 0) return {r.e.x, tip, r.e.z};
    double off = 0.4 * r.L + kOpen * s * (1 - std::exp(-from_te / s));
    double g = 1 + kSpread * s / (0.5 * ltot);
    P2 A{centre.x + g * (r.e.x + off * r.nrm.x - centre.x), g * (r.e.z + off * r.nrm.z)};
    return {(1 - w) * (r.e.x + s * r.d.x) + w * A.x, tip + (1 - w) * s * r.d.y + w * s, (1 - w) * (r.e.z + s * r.d.z) + w * A.z};
  }
  // Nodes of the hole curve, n = 0 trailing edge .. side nose (upper half).
  std::vector<Vec3> hole_nodes(double s) const {
    std::vector<Vec3> o(side + 1);
    if (s == 0) { for (int n = 0; n <= side; ++n) { Rim r = rim_at(rim->inverse(sc[side - n] * ltot)); o[n] = {r.e.x, tip, r.e.z}; } return o; }
    std::vector<Vec3> h(D + 1); Vec l(D + 1);
    for (int q = 0; q <= D; ++q) { h[q] = hole(R[q], s); if (q) l[q] = l[q - 1] + std::hypot(h[q].x - h[q - 1].x, h[q].z - h[q - 1].z); }
    double w = s * s / (s * s + kSlide * kSlide);
    int q = 0, c = 0;
    for (int i = 0; i <= side; ++i) {             // from the nose
      double t = sc[i] * ltot;
      while (q < D - 1 && R[q + 1].l < t) ++q;
      double f = (t - R[q].l) / (R[q + 1].l - R[q].l), u = (1 - w) * (l[q] + f * (l[q + 1] - l[q])) + w * scf[i] * l[D];
      while (c < D - 1 && l[c + 1] < u) ++c;
      f = (u - l[c]) / (l[c + 1] - l[c]);
      o[side - i] = hole(rim_at(R[c].U + f * (R[c + 1].U - R[c].U)), s);
    }
    o[0] = hole(R[D], s); o[side] = hole(R[0], s); o[0].z = o[side].z = 0;
    return o;
  }

  // ---- one C-mesh in a plane y = const around a closed curve and its wake ----
  // up: nodes n = 0 trailing edge .. side nose; the lower half is its mirror image. h: first cell.
  struct Fan { std::vector<P2> p; Vec t; };       // points [i + ni j]; distance from the wall in the middle of the nose
  // shell: distance s of the shell. Lines much nearer to the sheet than s spread out evenly, kSheetCell s apart; lines much
  // farther away stay where they are in the tip plane.
  Fan fan(const std::vector<P2>& up, double shell) const {
    const double h = S.h, even = kSheetCell * shell / (1 + kSheetCell * shell * S.nj / (0.7 * far));
    std::vector<P2> c(ni);
    for (int n = 0; n <= side; ++n) { c[wake + n] = up[n]; c[wake + 2 * side - n] = {up[n].x, -up[n].z}; }
    double xte = up[0].x, W = centre.x + 0.45 * ltot + far - xte;
    double h0 = 1.1 * std::hypot(up[1].x - up[0].x, up[1].z - up[0].z) * side / kFine.side;
    Vec w = resample(geometric(shell > 0 ? 1.1 * kTe * ltot : h0, W, kFine.wake), wake);
    if (shell > 0) {                              // the same rule along the wake
      double h1 = std::max(0.0, 1.1 * std::hypot(up[1].x - up[0].x, up[1].z - up[0].z) - w[1]);
      for (int i = 1; i <= wake; ++i) w[i] = std::hypot(w[i], i * h1);
      double c = W / w[wake]; for (double& v : w) v *= c;
    }
    for (int i = 1; i <= wake; ++i) c[wake - i] = c[ni - 1 - wake + i] = {xte + w[i], 0};
    Vec ms = wall_normal(h + 0.3 * even, far, 220, 1.08), step(220);
    for (int l = 0; l < 220; ++l) step[l] = ms[l + 1] - ms[l];
    auto L = march(c, step, 1.0);
    Fan F; F.p.resize(size_t(ni) * nj); F.t = wall_normal(h, far, S.nj);
    for (int i = 0; i < ni; ++i) {
      Vec arc(L.size());
      for (size_t l = 1; l < L.size(); ++l) arc[l] = arc[l - 1] + std::hypot(L[l][i].x - L[l - 1][i].x, L[l][i].z - L[l - 1][i].z);
      double dw = i < wake ? w[wake - i] : i > ni - 1 - wake ? w[i - (ni - 1 - wake)] : 0;
      Vec t = wall_normal(std::min(h * std::exp(5 * std::min(1.0, dw / far)), 0.5 * far / S.nj), arc.back(), S.nj);
      if (even > 0) { for (int j = 1; j < nj; ++j) t[j] = std::hypot(t[j], j * even); double c = arc.back() / t[S.nj]; for (double& v : t) v *= c; }
      size_t l = 0;
      for (int j = 0; j < nj; ++j) {
        while (l + 2 < L.size() && arc[l + 1] < t[j]) ++l;
        double f = j == 0 ? 0 : j == nj - 1 ? 1 : (t[j] - arc[l]) / (arc[l + 1] - arc[l]);
        F.p[i + size_t(ni) * j] = mix(L[l][i], L[l + 1][i], f);
      }
    }
    return F;
  }

  // ---- block 1 ----
  static constexpr int NS = 25;                   // span stations with a marched C-mesh; planes between are interpolated
  Block A;
  std::vector<Vec> Ust;                           // surface parameter of the nodes at each station
  std::vector<Fan> st;
  double ys(int q) const { return tip * q / (NS - 1); }
  void weights(double yy, int& q0, double* w) const {
    q0 = std::clamp(int(yy / tip * (NS - 1)) - 1, 0, NS - 4);
    double t[4]; for (int c = 0; c < 4; ++c) t[c] = ys(q0 + c);
    SampledWing::weights(t, yy, w);
  }
  Vec3 wall(int i, double yy, int q0, const double* w) const {   // wing node or wake node at span position yy
    int n = i - wake; bool low = n > side; if (low) n = 2 * side - n;
    if (n < 0) {
      double x = 0; int ii = i <= wake ? i : ni - 1 - i;
      for (int c = 0; c < 4; ++c) x += w[c] * st[q0 + c].p[ii].x;
      return {x, yy, 0};
    }
    double U = 0; for (int c = 0; c < 4; ++c) U += w[c] * Ust[q0 + c][n];
    if (n == 0) U = 1;
    if (n == side) U = 0;
    shape::Vec3 p = wing.point(0.5 + (low ? -0.5 : 0.5) * U, yy / tip);
    if (n == 0) p[2] = 0;
    return {p[0], yy, p[2]};
  }
  Vec lean_q, lean_L;                             // lean of the face k = tip by node i: slope at the wall and radius
  double lean(int i, double t) const { double L = lean_L[i]; return L <= 0 ? 0 : lean_q[i] * t / std::sqrt(1 + t * t / (L * L)) / (1 + std::pow(t / 0.3, 2)); }
  Vec3 family(int i, int j, double yy) const {
    int q0; double w[4]; weights(yy, q0, w);
    Vec3 p = wall(i, yy, q0, w);
    if (j) for (int c = 0; c < 4; ++c) { const auto& f = st[q0 + c].p; P2 u = f[i + size_t(ni) * j], v = f[i]; p.x += w[c] * (u.x - v.x); p.z += w[c] * (u.z - v.z); }
    return p;
  }

  std::vector<std::vector<Vec3>> H;               // hole nodes per shell
  void main_block() {
    st.resize(NS); Ust.resize(NS);
    parallel(NS, [&](int q) {
      Arc arc(wing, double(q) / (NS - 1)); Ust[q].resize(side + 1); std::vector<P2> up(side + 1);
      const Vec row = q == NS - 1 ? sc : streamwise(double(q) / (NS - 1));
      for (int n = 0; n <= side; ++n) {
        double U = Ust[q][n] = n == 0 ? 1 : n == side ? 0 : arc.inverse(row[side - n] * arc.l.back());
        shape::Vec3 p = wing.point(0.5 + 0.5 * U, arc.v); up[n] = {p[0], n == 0 || n == side ? 0 : p[2]};
      }
      st[q] = fan(up, 0);
    });
    // Far out every plane takes the shape of the tip plane; otherwise the change of chord, magnified by the distance,
    // skews the outer cells along the span.
    for (int q = 0; q < NS - 1; ++q) for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) {
      const P2 &e = st[NS - 1].p[i + size_t(ni) * j], &w0 = st[NS - 1].p[i]; P2& p = st[q].p[i + size_t(ni) * j];
      double b = smooth01(std::log(std::max(1e-9, std::hypot(e.x - w0.x, e.z - w0.z)) / 0.7) / std::log(40.0));
      p = mix(p, e, b);
    }
    lean_q.assign(ni, 0); lean_L.assign(ni, 0);
    for (int n = 1; n < 2 * side; ++n) {
      int u = n <= side ? n : 2 * side - n; Rim r = rim_at(Ust[NS - 1][u]);
      shape::Vec3 sv; wing.point(0.5 + 0.5 * r.U, 1, nullptr, &sv);        // along the span line, dy = tip
      double c = -(r.nrm.x * sv[0] + r.nrm.z * sv[2]) / tip;               // surface normal ~ section normal + c y
      lean_q[wake + n] = (std::tan(kLean) - c) / (1 + c * c); lean_L[wake + n] = r.L;
    }
    A = Block(ni, nj, nk);
    const Vec& t = st[NS - 1].t;
    parallel(K + 1, [&](int k) {
      double e = tip - y[k], w = std::exp(-e / 0.06) * smooth01(y[k] / 0.3);
      for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) A.at(i, j, k) = family(i, j, k == 0 ? 0.0 : y[k] - (j ? w * lean(i, t[j]) : 0));
    });
    H.resize(S.kout + 1);
    parallel(S.kout + 1, [&](int l) { H[l] = hole_nodes(s[l]); });
    parallel(S.kout, [&](int l1) {
      const int l = l1 + 1, k = K + l; const double sl = s[l];
      std::vector<P2> up(side + 1); for (int n = 0; n <= side; ++n) up[n] = {H[l][n].x, H[l][n].z};
      Fan F = fan(up, sl);
      for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) {
        int n = i - wake; if (n > side) n = 2 * side - n;
        const P2& f = F.p[i + size_t(ni) * j]; const Vec3& e = A.at(i, j, K); const P2& e0 = st[NS - 1].p[i + size_t(ni) * j];
        double ysheet = n >= 0 ? H[l][n].y : tip + sl, tj = t[j], dec = 1 / (1 + std::pow(sl / 0.1, 2));
        double dw = n < 0 ? st[NS - 1].p[i].x - st[NS - 1].p[wake].x : 0, far2 = j ? tj * tj + dw * dw : dw * dw, g = far2 / (far2 + 9 * sl * sl);
        Vec3 u{f.x + (e.x - e0.x) * dec, ysheet + (e.y - tip) * dec, f.z + (e.z - e0.z) * dec};
        A.at(i, j, k) = {u.x + g * (e.x - u.x), u.y + g * (e.y + sl - u.y), u.z + g * (e.z - u.z)};
        if (j == 0) { A.at(i, j, k).z = f.z; if (n >= 0) A.at(i, j, k) = {f.x, ysheet, f.z}; }
      }
    });
    for (int k = 0; k < nk; ++k) for (int i = 0; i <= wake; ++i) A.at(ni - 1 - i, 0, k) = A.at(i, 0, k);   // wake cut
  }

  // ---- tip blocks: one 2-D pattern, used on the unrolled cap and inside the hole curve of every shell ----
  struct Node { double x, t, T; bool up; };       // streamwise place, depth (0 edge, 1 middle), half width there
  struct Pattern { std::vector<Node> ring, inner, kite, front; std::vector<double> part; };   // front, part: nose piece of the ring
  // X, T: place and half width of the edge nodes n = 0 trailing edge .. side nose; e: first cell inside the edge.
  Pattern pattern(const Vec& X, const Vec& T, double e) const {
    Pattern Q; const int nf = a + nx; const double tA = T[a], tF = T[nf], xA = X[a], xF = X[nf];
    auto ring_part = [&](double len) { return resample(geometric(std::min(e / len, 1.1 / kFine.ring), 1, kFine.ring), nr); };
    auto depth = [&](double w, double last) {
      Vec fine = geometric(std::min(e / (0.4 * w), 1.1 / kFine.ring), 1, kFine.ring), r = resample(fine, nr), d(a + 1);
      for (int n = 0; n <= nr; ++n) d[n] = 0.4 * r[n];
      Vec in = resample(vinokur(0.4 * (1 - fine[kFine.ring - 1]), last, 0.6, kFine.half), S.half);
      for (int n = 1; n <= S.half; ++n) d[nr + n] = 0.4 + in[n];
      d[a] = 1;
      return d;
    };
    const double wide = std::clamp(0.3 * (X[a - 1] - xA) / tA * S.half / kFine.half, 0.06, 0.3);
    std::vector<Vec> F(side + 1);
    for (int n = a; n <= nf; ++n) F[n] = depth(T[n], 0.06 + (wide - 0.06) * std::exp(-std::pow((xA - X[n]) / (6 * tA), 2)));
    auto column = [&](int n, int q) {
      bool up = q <= a; double t = F[n][up ? q : 2 * a - q];
      double wa = std::exp(-std::pow((xA - X[n]) / (4 * tA), 2)), wf = std::exp(-std::pow((X[n] - xF) / (3 * tF), 2));
      double nose = t < 0.4 ? t / 0.4 : 1 - 0.8 * std::sin(M_PI / 2 * (t - 0.4) / 0.6);
      return Node{X[n] - 0.45 * tA * std::pow(t, 1.6) * wa + 0.23 * tF * nose * wf, t, T[n], up};
    };
    Q.ring.resize(size_t(nring + 1) * (nr + 1)); Q.inner.resize(size_t(nx + 1) * (m + 1)); Q.kite.resize(size_t(a + 1) * (a + 1));
    for (int i = 0; i <= nring; ++i) for (int q = 0; q <= nr; ++q)
      if (i <= nx) Q.ring[i + (nring + 1) * q] = column(a + i, q);
      else if (i >= nx + m) Q.ring[i + (nring + 1) * q] = column(a + nring - i, 2 * a - q);
    for (int i = nx; i <= nx + m; ++i) Q.front.push_back(column(nf, nr + i - nx));
    Q.part = ring_part(tF);
    for (int i = 0; i <= nx; ++i) for (int q = 0; q <= m; ++q) Q.inner[i + (nx + 1) * q] = column(a + i, nr + q);
    // The kite is folded along the wedge's middle line: line p leaves the upper edge at node p, square to it, meets line
    // q = p of the lower edge on the middle line, and line q then runs on toward the ring.
    for (int n = 0; n <= a; ++n) {
      Vec t{0};
      if (n) {
        double dr = std::hypot(X[n - 1] - X[n], T[n - 1] - T[n]), w = std::pow(double(n) / a, 4);
        t = resample(depth(std::max(T[n], 0.5 * tA), wide), n);
        if (n > 1) {
          double last = std::clamp(0.35 * dr / T[n], std::min(1 - t[n - 1], 0.35), 0.85);
          Vec v = vinokur(std::min(e / T[n], 0.9 * (1 - last) / (n - 1)), last, 1, n);
          for (int q = 0; q <= n; ++q) t[q] = w * t[q] + (1 - w) * v[q];
        }
      }
      for (int q = 0; q <= n; ++q) for (bool up : {true, false}) {
        Node x{X[n] - 0.45 * T[n] * std::pow(t[q], 1.6), t[q], T[n], up};
        if (n == a) x = column(a, up ? q : 2 * a - q);
        if (q == n && !up) break;
        (up ? Q.kite[n + (a + 1) * q] : Q.kite[q + (a + 1) * n]) = x;
      }
    }
    return Q;
  }

  Block B[3];
  void tip_blocks() {
    // Pattern on the cap: streamwise place = arc along the rim, half width = quarter circle.
    Vec X(side + 1), T(side + 1); std::vector<Rim> node(side + 1);
    for (int n = 0; n <= side; ++n) { node[n] = rim_at(Ust[NS - 1][n]); X[n] = node[n].l; T[n] = 0.5 * M_PI * node[n].T; }
    const Pattern C = pattern(X, T, 1.2 * kFine.h);
    // A cap point with everything the volume lines need.
    struct Foot { Vec3 c, d; double t, L; int rim; bool up; };
    auto foot = [&](double x, double th, bool up, double t, int n) {
      double U = rim->inverse(x);
      Foot f; f.c = V3(cap.point(U, cap_v(th, up))); f.t = t; f.rim = n; f.up = up;
      Vec3 nn = V3(cap.normal(U, cap_v(th, up)));
      if (t >= 1) { nn.z = 0; f.c.z = 0; }
      f.d = direction(nn, t);
      Rim r = rim_at(U); f.L = r.L;
      if (n == 0) { f.d = {0, 1, 0}; f.L = 0; }
      return f;
    };
    auto plain = [&](const Node& q, int n) { return foot(q.x, 0.5 * M_PI * q.t, q.up, q.t, n); };
    std::vector<Foot> f[3];
    const int nf = a + nx;
    f[0].resize(C.ring.size()); f[1].resize(C.inner.size()); f[2].resize(C.kite.size());
    auto rim_of = [&](int i) { int n = a + i; return n <= side ? n : 2 * side - n; };     // ring index to edge node
    for (int i = 0; i <= nring; ++i) for (int q = 0; q <= nr; ++q) {
      Foot& g = f[0][i + (nring + 1) * q];
      if (i <= nx || i >= nx + m) { g = plain(C.ring[i + (nring + 1) * q], rim_of(i)); continue; }
      // In front the cap is nearly a half disc around the nose: straight lines in polar coordinates there.
      const Node& o = C.front[i - nx]; double sg = a + i <= side ? 1 : -1;
      P2 e{0, sg * X[rim_of(i)]}, oo{o.x * std::sin(0.5 * M_PI * o.t), (o.up ? 1 : -1) * o.x * std::cos(0.5 * M_PI * o.t)};
      P2 p = mix(e, oo, C.part[q]);
      if (i == nx + S.half) p.z = 0;
      g = foot(std::hypot(p.x, p.z), std::atan2(p.x, std::abs(p.z)), p.z >= 0, C.part[q] * o.t, rim_of(i));
      if (q == nr) g = plain(o, nf);
      if (i == nx + S.half) { g.c.z = 0; g.d.z = 0; }
      if (q == 0) { g.up = sg > 0; g.t = 0; }
    }
    for (int i = 0; i <= nx; ++i) for (int q = 0; q <= m; ++q) f[1][i + (nx + 1) * q] = plain(C.inner[i + (nx + 1) * q], a + i);
    for (int p = 0; p <= a; ++p) for (int q = 0; q <= a; ++q) f[2][p + (a + 1) * q] = plain(C.kite[p + (a + 1) * q], std::max(p, q));
    const int n1[3] = {nring + 1, nx + 1, a + 1}, n2[3] = {nr + 1, m + 1, a + 1}, nJ = S.kout + 1;
    for (int b = 0; b < 3; ++b) B[b] = Block(n1[b], nJ, n2[b]);
    parallel(nJ, [&](int l) {
      const double sl = s[l]; const auto& h = H[l];
      Pattern P;
      if (l) {
        Vec Xh(side + 1), Th(side + 1);
        for (int n = 0; n <= side; ++n) { Xh[n] = h[n].x; Th[n] = h[n].z; }
        P = pattern(Xh, Th, 1.2 * kFine.h + kRimCell * sl);
      }
      auto flat = [](const Node& q) { return P2{q.x, (q.up ? 1 : -1) * q.T * (1 - q.t)}; };
      for (int b = 0; b < 3; ++b) for (int q = 0; q < n2[b]; ++q) for (int i = 0; i < n1[b]; ++i) {
        const Foot& g = f[b][i + size_t(n1[b]) * q]; Vec3& o = B[b].at(i, l, q);
        if (l == 0) { o = g.c; continue; }
        P2 e;
        if (b == 0) {
          if (i <= nx || i >= nx + m) e = flat(P.ring[i + (nring + 1) * q]);
          else {
            const Vec3& r = h[rim_of(i)]; double sg = a + i <= side ? 1 : -1;
            e = mix({r.x, sg * r.z}, flat(P.front[i - nx]), P.part[q]);
          }
        } else e = flat(b == 1 ? P.inner[i + (nx + 1) * q] : P.kite[i + (a + 1) * q]);
        const double w = g.L > 0 ? w_near(sl / g.L) : 1;
        const Rim& r = node[g.rim]; const Vec3& hr = h[g.rim]; double sg = g.up ? 1 : -1, fade = (1 - g.t) * (1 - g.t);
        // Difference between the hole curve and the straight line from the rim, handed inward.
        Vec3 near = add(g.c, sl, g.d);
        near.x += fade * (hr.x - (r.e.x + sl * r.d.x)); near.z += fade * sg * (hr.z - (r.e.z + sl * r.d.z)); near.y += fade * (hr.y - (tip + sl * r.d.y));
        double yfar = tip + sl + (g.c.y - tip) / (1 + std::pow(sl / 0.3, 2));
        o = {near.x + w * (e.x - near.x), near.y + w * (yfar - near.y), near.z + w * (e.z - near.z)};
      }
      // Shared points are copied, so that the joins are bit-identical.
      auto edge = [&](int i) -> const Vec3& { return A.at(wake + i, 0, K + l); };
      for (int i = 0; i <= nring; ++i) B[0].at(i, l, 0) = edge(a + i);
      for (int n = 0; n <= a; ++n) { B[2].at(n, l, 0) = edge(n); B[2].at(0, l, n) = edge(2 * side - n); }
      for (int q = 0; q <= nr; ++q) { B[2].at(a, l, q) = B[0].at(0, l, q); B[2].at(q, l, a) = B[0].at(nring, l, q); }
      for (int i = 0; i <= nx; ++i) { B[1].at(i, l, 0) = B[0].at(i, l, nr); B[1].at(i, l, m) = B[0].at(nring - i, l, nr); }
      for (int q = 0; q <= m; ++q) B[1].at(nx, l, q) = B[0].at(nx + q, l, nr);
      for (int q = 0; q <= S.half; ++q) { B[2].at(a, l, nr + q) = B[1].at(0, l, q); B[2].at(nr + q, l, a) = B[1].at(0, l, m - q); }
    });
  }

  Grid build() {
    main_block(); tip_blocks();
    Grid g; g.case_name = shocks ? "onera_m6_shock" : "onera_m6"; g.level = level; g.first_cell = S.h;
    g.blocks = {std::move(A), std::move(B[0]), std::move(B[1]), std::move(B[2])};
    const int K1 = K + 1, iu = wake + 1, il = ni - wake, nJ = S.kout + 1;   // 1-based: tip plane, upper and lower trailing edge
    auto bc = [&](const char* type, Side p, const char* wall = "") { g.patches.push_back({type, p, {}, false, wall}); };
    auto join = [&](Side p, Side q, bool swap) { g.patches.push_back({"ONE_TO_ONE", p, q, swap, ""}); };
    bc("WALL", {1, JMIN, 1, K1, iu, il}, "wing");
    for (int b = 2; b <= 4; ++b) bc("WALL", {b, JMIN, 1, g.blocks[b - 1].nk, 1, g.blocks[b - 1].ni}, "wing_tip");
    bc("Symmetry-Y", {1, KMIN, 1, ni, 1, nj});
    bc("FARFIELD", {1, KMAX, 1, ni, 1, nj});
    bc("FARFIELD", {1, IMIN, 1, nj, 1, nk});
    bc("FARFIELD", {1, IMAX, 1, nj, 1, nk});
    bc("FARFIELD", {1, JMAX, 1, nk, 1, ni});
    for (int b = 2; b <= 4; ++b) bc("FARFIELD", {b, JMAX, 1, g.blocks[b - 1].nk, 1, g.blocks[b - 1].ni});
    join({1, JMIN, 1, nk, 1, iu}, {1, JMIN, 1, nk, ni, il}, false);                          // wake cut
    join({1, JMIN, K1, nk, iu, iu + a}, {4, KMIN, 1, a + 1, 1, nJ}, true);                   // upper kite edge
    join({1, JMIN, K1, nk, iu + a, il - a}, {2, KMIN, 1, nring + 1, 1, nJ}, true);           // section edge
    join({1, JMIN, K1, nk, il - a, il}, {4, IMIN, 1, nJ, a + 1, 1}, false);                  // lower kite edge
    join({4, IMAX, 1, nJ, 1, nr + 1}, {2, IMIN, 1, nJ, 1, nr + 1}, false);
    join({4, IMAX, 1, nJ, nr + 1, a + 1}, {3, IMIN, 1, nJ, 1, S.half + 1}, false);
    join({4, KMAX, 1, nr + 1, 1, nJ}, {2, IMAX, 1, nJ, 1, nr + 1}, true);
    join({4, KMAX, nr + 1, a + 1, 1, nJ}, {3, IMIN, 1, nJ, m + 1, S.half + 1}, true);
    join({2, KMAX, 1, nx + 1, 1, nJ}, {3, KMIN, 1, nx + 1, 1, nJ}, false);
    join({2, KMAX, nx + 1, nx + m + 1, 1, nJ}, {3, IMAX, 1, nJ, 1, m + 1}, true);
    join({2, KMAX, nx + m + 1, nring + 1, 1, nJ}, {3, KMAX, nx + 1, 1, 1, nJ}, false);
    return g;
  }
};
}  // namespace mesh::roundtip
