// Mesh around the round tip cap of a swept wing with a blunt trailing edge (NASA CRM), used by genwb3d.cpp.
//
// The method follows roundtip3d.hpp (ONERA M6). Across the rim, the joint of wing and cap, the wall is nearly smooth, so three
// blocks share 180 degrees there. The face between inboard and outboard shells leans inboard by 30 degrees and the sheet
// between the outboard shell and the cap blocks leans outboard by 30 degrees; both level off within the local radius L.
// Farther out the sheet opens like a cone and the cells next to it grow with the distance s from the cap.
// Differences from the M6: camber, sweep (the wall normal is not in the section plane), a blunt base, and behind it the end
// face of the cap, a triangle 0.0019 wide and 0.006 high whose sides are 90-degree edges.
#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

#include "airplane3d.hpp"
#include "dist3d.hpp"
#include "quality3d.hpp"

namespace mesh {
inline Vec3 along(const Vec3& a, double t, const Vec3& b) { return {a.x + t * b.x, a.y + t * b.y, a.z + t * b.z}; }
inline Vec3 unit(const Vec3& a) { double m = norm(a); return {a.x / m, a.y / m, a.z / m}; }

struct RoundTip {
  static constexpr double kOpen = 0.25;               // slope of the sheet far out
  static constexpr double kSheetCell = 0.014, kRimCell = 0.014;   // growth of the first cell on either side of the sheet per unit s
  static constexpr double tan30 = 0.57735026918962576;
  const WingSurface& wing; const Surface3& cap; double tip;
  int n = 0, lc = 0, base = 0, mid = 0;              // nodes around the section; lower corner; base cells; middle of the base
  // Rim: densely sampled closed curve (arc length from the first node) and the nodes' places on it.
  std::vector<double> arc; std::vector<Vec3> pt; double perim = 0;
  std::vector<double> at;                             // arc of node i
  std::vector<Vec3> e, nrm, nml, b, d;                // node, section normal, wall normal, wall tangent outboard, sheet direction
  std::vector<double> far;                            // distance over which the sheet levels off: more behind the base, whose end face leans aft
  std::vector<double> L, q;                           // turning radius; tilt of the k = tip face at the wall

  RoundTip(const WingSurface& w, const Surface3& c) : wing(w), cap(c), tip(w.y_tip()) {}

  Vec3 curve(double a) const {                        // point of the rim at arc a
    a = std::fmod(a, perim); if (a < 0) a += perim;
    size_t m = size_t(std::upper_bound(arc.begin(), arc.end(), a) - arc.begin()); m = std::clamp(m, size_t(1), arc.size() - 1) - 1;
    return along(pt[m], (a - arc[m]) / (arc[m + 1] - arc[m]), sub(pt[m + 1], pt[m]));
  }
  Vec3 normal_over(double a, double w) const {        // section normal averaged over the arc a - w .. a + w
    Vec3 t = sub(curve(a + w), curve(a - w)); double m = std::hypot(t.x, t.z);
    return {t.z / m, 0, -t.x / m};                    // the nodes run up the base and forward over the top: outward
  }
  // nodes: the wing nodes at the tip in mesh order. params: section parameter s of each side node (base nodes: unused).
  void setup(const std::vector<Vec3>& nodes, int lc_, int base_, const std::vector<double>& params) {
    n = int(nodes.size()); lc = lc_; base = base_; mid = lc + base / 2; e = nodes;
    // Rim curve through all nodes, with extra points between them.
    const int fine = 24; arc = {0}; pt = {e[0]}; at.assign(n, 0);
    for (int i = 0; i < n; ++i) {
      const bool flat = i >= lc && i < lc + base; double s0 = params[i], s1 = params[(i + 1) % n];
      if (i == lc + base) s0 = 1;                     // upper corner; the lower one is s = -1
      if (i == lc - 1) s1 = -1;
      for (int m = 1; m <= fine; ++m) {
        Vec3 p = m == fine ? e[(i + 1) % n] : flat ? along(e[i], double(m) / fine, sub(e[i + 1], e[i])) : wing.section(tip, s0 + (s1 - s0) * m / fine);
        arc.push_back(arc.back() + std::hypot(p.x - pt.back().x, p.z - pt.back().z)); pt.push_back(p);
      }
      if (i + 1 < n) at[i + 1] = arc.back();
    }
    perim = arc.back();
    nrm.resize(n); nml.resize(n); b.resize(n); d.resize(n); L.resize(n); q.resize(n);
    std::vector<double> l0(n);
    for (int i = 0; i < n; ++i) {
      double gap = std::min(at[i] - (i ? at[i - 1] : at[n - 1] - perim), (i + 1 < n ? at[i + 1] : perim) - at[i]);
      nrm[i] = normal_over(at[i], 0.02 * gap);
      Vec3 in = span_tangent(i, params); in = along({0, 0, 0}, 1 / in.y, in);          // dy = 1
      nml[i] = unit({nrm[i].x, -(nrm[i].x * in.x + nrm[i].z * in.z), nrm[i].z});
      b[i] = unit(along({0, 1, 0}, -nml[i].y, nml[i]));
      d[i] = along(nml[i], tan30, b[i]);
      q[i] = dot(nrm[i], b[i]) + tan30 * dot(nrm[i], nml[i]);
      const double u = i >= lc && i <= lc + base ? 1 : std::abs(params[i]);
      Vec3 up = cap.point(u, 1), lo = cap.point(u, 0), top = cap.point(u, 0.5);
      l0[i] = std::hypot(0.5 * norm(sub(up, lo)), norm(sub(top, along(up, 0.5, sub(lo, up)))));
    }
    for (int it = 0; it < 6; ++it) { L = l0; for (int i = 0; i < n; ++i) l0[i] = 0.25 * L[(i + n - 1) % n] + 0.5 * L[i] + 0.25 * L[(i + 1) % n]; }
    L = l0; far = L;
    { const double W = 0.02; for (int i = 0; i < n; ++i) { double a = std::max(0.0, std::max(at[lc] - at[i], at[i] - at[lc + base])); a = std::min(a, std::max(0.0, perim - at[i] + at[lc])); far[i] *= 1 + (late - 1) * std::exp(-a * a / (W * W)); } }
    tabulate();
  }
  Vec3 span_tangent(int i, const std::vector<double>& params) const {
    auto p = [&](double y) {
      if (i >= lc && i <= lc + base) { Vec3 lo = wing.section(y, -1), up = wing.section(y, 1); return along(lo, double(i - lc) / base, sub(up, lo)); }
      return wing.section(y, params[i]);
    };
    const double h = 1e-4; Vec3 a = p(tip), c = p(tip - h), f = p(tip - 2 * h);
    return {(3 * a.x - 4 * c.x + f.x) / (2 * h), (3 * a.y - 4 * c.y + f.y) / (2 * h), (3 * a.z - 4 * c.z + f.z) / (2 * h)};
  }
  double late = 3;                                    // behind the base the sheet levels off this many times later
  static double level(double s, double l) { return s / std::sqrt(1 + s * s / (l * l)); }
  // The sheet in two parts. opening: the rim moved along y and widened like a cone; far out the nodes slide along it toward even
  // spacing. turn: the start at 30 degrees outboard of the wall normal, which levels off within the turning radius.
  static constexpr double kSlide = 0.15;
  Vec3 opening(int i, double s) const {
    if (s <= 0) return e[i];
    const int c = mid, up = i >= c && i <= c + n / 2;         // the even spacing is counted from the middle of the base
    const double a0 = at[c], a1 = at[c + n / 2], even = up ? a0 + (a1 - a0) * (i - c) / (n / 2) : a1 + (perim - a1 + a0) * ((i - c - n / 2 + n) % n) / (n / 2);
    const double w = 0.85 * s * s / (s * s + kSlide * kSlide), here = i < c ? at[i] + perim : at[i], a = here + w * (even - here);
    Vec3 p = along(e[i], 1, sub(curve(a), curve(at[i]))), out = normal_over(a, std::clamp(1.5 * kOpen * s, 1e-7, 0.2 * perim));
    return {p.x + kOpen * s * out.x, tip + s, p.z + kOpen * s * out.z};
  }
  // The turn as felt at distance t from the sheet (0: on it).
  Vec3 turn(int i, double s, double t) const {
    if (s <= 0) return {0, 0, 0};
    const double g = level(s, far[i]) / (1 + t * t / (4 * far[i] * far[i])); Vec3 v = look(turns, i, s);   // averaged over an arc as long as s, the same all along the line
    return {g * v.x, g * v.y / (1 + s * s / 0.09), g * v.z};
  }
  Vec3 turn0(int i) const { return {d[i].x - kOpen * nrm[i].x, d[i].y - 1, d[i].z - kOpen * nrm[i].z}; }
  // Node i of the sheet at distance s from the cap.
  Vec3 hole(int i, double s) const { return s <= 0 ? e[i] : along(opening(i, s), 1, turn(i, s, 0)); }
  // Shift of the k = tip face at distance t from the wing: it leaves node i tilted inboard and levels off within the turning
  // radius. Neighbouring nodes at the edges of the base lean in different directions, so the shift is averaged over an arc
  // as long as t. Tabulated over log t.
  static constexpr double t0 = 1e-7, step = 0.15; static constexpr int NT = 150;
  std::vector<Vec3> leans, turns;
  void tabulate() {
    leans.assign(size_t(NT) * n, {}); turns = leans;
    for (int k = 0; k < NT; ++k) {
      const double t = t0 * std::exp(step * k), wide = std::min(0.7 * t, 0.12 * perim);
      std::vector<Vec3> v(n), u(n); std::vector<double> len(n);
      for (int i = 0; i < n; ++i) {
        v[i] = along({0, 0, 0}, -q[i] / std::sqrt(1 + t * t / (L[i] * L[i])) / (1 + t * t / 0.09), b[i]); u[i] = turn0(i);
        len[i] = 0.5 * ((i + 1 < n ? at[i + 1] : perim + at[0]) - (i ? at[i - 1] : at[n - 1] - perim));
      }
      for (int i = 0; i < n; ++i) {
        Vec3 s = along({0, 0, 0}, len[i], v[i]), r = along({0, 0, 0}, len[i], u[i]); double w = len[i];
        for (int dir : {1, -1}) for (int m = 1; m < n / 2; ++m) {
          int c = (i + dir * m + n) % n; double a = std::abs(at[c] - at[i]); a = std::min(a, perim - a);
          if (a > 5 * wide) break;
          double g = len[c] * std::exp(-a * a / (wide * wide)); s = along(s, g, v[c]); r = along(r, g, u[c]); w += g;
        }
        leans[i + size_t(n) * k] = along({0, 0, 0}, 1 / w, s); turns[i + size_t(n) * k] = along({0, 0, 0}, 1 / w, r);
      }
    }
  }
  Vec3 look(const std::vector<Vec3>& table, int i, double t) const {
    const double x = std::clamp(std::log(std::max(t, t0) / t0) / step, 0.0, NT - 1.001); const int k = int(x);
    const Vec3 &a = table[i + size_t(n) * k], &c = table[i + size_t(n) * (k + 1)];
    return along(a, x - k, sub(c, a));
  }
  Vec3 lean(int i, double t) const { return along({0, 0, 0}, t, look(leans, i, t)); }
};
}  // namespace mesh
