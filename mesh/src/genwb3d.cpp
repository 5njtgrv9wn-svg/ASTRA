// Wing-body half-model meshes: bin/genwb3d <case> <coarse|medium|fine> <grids root>
//
// Cases: crm_wb (NASA Common Research Model, model/shapes/crm_wb.bsp) and wb_standin (analytic trial shape).
// Topology (mesh/crm_layout.md): one O-mesh around the wing on nested shells around the fuselage, and a filled tip.
//   1 inboard shell   i around the wing section, j from the wing to the symmetry plane, k from the body to the tip
//   2 outboard shell  the same, tip to far field
//   3 ring, 4 inner   on the tip cap, j outboard
// i starts on the lower surface a few cells ahead of the lower trailing-edge corner, then goes up the base,
// forward over the upper surface, round the nose and back along the lower surface.
#include <chrono>
#include <iostream>
#include <map>
#include <memory>
#include <thread>
#include <atomic>

#include "airplane3d.hpp"
#include "grid.hpp"
#include "quality3d.hpp"
#include "sheet3d.hpp"
#include "spacing.hpp"
#include "tools3d.hpp"
#include "dist3d.hpp"
#include "mend3d.hpp"
#include "slide3d.hpp"
#include "wbtip3d.hpp"

using namespace mesh;
using Vec = std::vector<double>;

namespace {
// ---- cells per level ----
// Layer counts (nj from the wing, kout from the tip cap) are chosen apart from the surface counts: 1.2 growth fixes them.
// kin runs from the body to the tip and needs fine cells at both ends, about 45 + 25 layers plus the span between.
struct Size { int base, side, nj, kin, kout, ring, half; double h; };
struct Level { const char* name; Size n; };
constexpr Level kLevels[] = {
  // name    base side  nj  kin kout ring half first cell
  {"coarse", {6,  57,  80,  96, 80,  14, 5, 2.0 * 5.3e-6}},
  {"medium", {8,  76,  88, 100, 88,  16, 6, 1.5 * 5.3e-6}},
  {"fine",   {12, 114, 96, 102, 90,  18, 9, 5.3e-6}},
  {"fine_tail", {12, 90, 90, 102, 90, 18, 9, 5.3e-6}},     // room for the horizontal tail below 5 M cells (gentail3d.cpp)
};
// The largest mesh for a final result, scaled in this one row; cells follow the shock along the span (streamwise below).
const Size kDisplay = {16, 184, 96, 164, 100, 24, 12, 5.3e-6};
constexpr long long kMostCells = 5000000, kMostDisplay = 15000000;
constexpr int kSide = 114;                              // the points on the wing are designed for this many cells per side
constexpr double far = 100, kLayer = 0.03;              // far field; distance up to which growth stays at the wall value
constexpr double kGrow = 1.18, kGrowCap = 1.17, kGrowOut = 1.2;

// ---- where the lines land on the symmetry line; set by trial, NAME=value on the command line overrides ----
using Tune = std::map<std::string, double>;
const Tune kStandIn = {
  {"BETA", 0.458},    // share of points placed where lines would arrive squarely
  {"KAPPA", 0.197},   // decay of the rest away from the wing, at the body ...
  {"KAPD", 0.185},    // ... and far from it
  {"POLE", 0.0396},   // spacing left at nose and tail tip, at the body ...
  {"POLD", 0.497},    // ... and its increase with distance
  {"TAIL", 0.0876},   // extra points near the tail tip ...
  {"TLEN", 0.908},    // ... and the length over which they fade
  {"SLIDE", 0.3},     // freedom of points to move along their line, as a share of the distance to its ends
  {"PASSES", 14},     // rounds of moving them, and smoothing sweeps along the line in each
  {"SMOOTH", 30},
  {"ENDS", 0.0561},   // distance from the symmetry line where that freedom fades
  {"LAND", 0.406},    // sine of the smallest angle at which the last piece of a line may meet the symmetry line
  {"STILL", 0.21},    // distance from the body over which the k lines stay square to it
  {"ROUNDS", 0},      // rounds of elliptic smoothing (0: field lines only) ...
  {"GLIDE", 300},     // rounds of evening out the surface mesh by sliding,
  {"PRE", 300},       // before that, rounds without the length law of the two ends,
  {"TURNS", 1},       // as many times over, each with new target lengths;
  {"LAST2", 300},     // then rounds with the lengths reached as targets, to repair the angles,
  {"EVEN2", 10},
  {"SIZE2", 3},
  {"EVEN", 40},      // smoothing of the lengths it aims for, weight on area, and distance from the wing where it begins
  {"SIZE", 1},
  {"ACROSS", 60},     // sweeps smoothing the shifts along the lines from line to line,
  {"FADE", 1},        // which fades out within this distance of the symmetry plane,
  {"ORDER", 4},       // as this power of the distance,
  {"AGAIN", 10},      // sweeps smoothing the target lengths across the lines after that,
  {"NEAR", 0.03},
  {"FINE", 0.1},     // length factors at nose and tail, and how far they reach
  {"FINET", 0.03},
  {"REACH", 2},
  {"HN", 0},          // cell lengths at the nose point and at the tail edge on fine (0: shares only), their growth with distance,
  {"HT", 0.035},
  {"HG", 0.1},
  {"HL", 1.5},        // the distance over which this law fades out, and the last cell of the lines in these lengths
  {"HJ", 1},
  {"HS", 0.1},        // and the growth of the cells along the lines,
  {"HD", 0.3},        // the growth of all this with distance from the body, and the square of the distance over which the shells follow,
  {"HF", 0.36},
  {"BEND", 0.15},     // distance over which lines square to the body turn into the free ones,
  {"HK", 10},         // extra weight on these lengths against cell shape at the two ends, and its reach,
  {"HR", 0.5},
  {"FAN", 20},        // tilt in degrees of the lines leaving the tail edge, and how much more at its ends
  {"FANEND", 20},
  {"FANFAR", -1},     // the tilt at the ends of the edge that is left farther out, as a share (negative: all of it), and the distance over which
  {"FANLEN", 0.05},   // the rest of it goes away
  {"KEEP", 0.1},      // tip cap, repair behind the trailing edge: weight on volume,
  {"JN", 0.4},        // smallest sines wanted near the wall in the first and in the second pass,
  {"FN", 0.37},
  {"ZONE", 16},       // width of the zone of the second pass in cells of the coarse level, its rounds,
  {"FR", 150},
  {"HOLD", 5},        // and the weights on the spacing of the layers and against their fast growth
  {"ST", 300},
  {"LF", 3},          // the sheet past the tip levels off so many times later behind the trailing edge
  {"LAYER", 0.04},    // distance from wing and body, and from the tip cap, over which the growth limit holds
  {"LAYERT", 0.03},
  {"THIN", 0.01},     // distance from body and tip over which shells share these shifts
  {"LAST", 0.24},     // smallest sine wanted at the end in the layers of the cap beyond those near the wall (fine only)
  {"SIDE", 0}, {"NJ", 0}, {"KIN", 0}, {"KOUT", 0}, {"RING", 0}, {"HALF", 0}, {"BASE", 0},    // other cell numbers than the table's
  {"NOSE", 0},        // arc fraction of the first cell at the nose, level display (0: that of WingShock)
  {"RE", 0},          // growth of the spanwise cells inboard of the tip (0: 1.45)
  {"FREE", 0.03},     // ... and the distance from the wing beyond which it takes over
};
const Tune kCrm = [] {
  Tune t = kStandIn;
  for (auto [name, v] : std::initializer_list<std::pair<const char*, double>>{{"ROUNDS", 40}, {"HN", 0.02}, {"HT", 0.025}, {"HL", 2}, {"HJ", 0.6}, {"HS", 0.1}, {"FAN", 28}, {"BEND", 0.1}, {"HD", 0.1}, {"HF", 1},
         {"TURNS", 4}, {"GLIDE", 50}, {"EVEN", 5}, {"SIZE", 3}, {"ACROSS", 300}, {"FADE", 2.5}, {"ORDER", 2}, {"LAST2", 150}, {"EVEN2", 10}, {"SIZE2", 1}}) t.at(name) = v;
  return t;
}();
// The fine level has nodes enough to be gathered more gently.
const Tune kCrmFine = [] { Tune t = kCrm; t.at("HT") = 0.03; t.at("HJ") = 0.8; t.at("TURNS") = 3; return t; }();
const Tune kCrmDisplay = [] { Tune t = kCrmFine; t.at("RE") = 1.3; t.at("GLIDE") = 100; t.at("FANFAR") = 0.7; t.at("FANLEN") = 0.04; t.at("BEND") = 0.145; return t; }();

Vec3 add(const Vec3& a, const Vec3& b, double t = 1) { return {a.x + t * b.x, a.y + t * b.y, a.z + t * b.z}; }

// Cells growing from h at one end (five equal, ratio r up to cell n1, then rm) and from e at the other (ratio re), with a largest size H in
// between that is solved for. If even H = infinity falls short of L, rm is raised instead.
Vec two_sided(double h, double r, double L, double e, double re, int n, int n1, double rm) {
  Vec s(n + 1);
  Vec back(n); { double b = e; for (int i = n; i-- > 0; b *= re) back[i] = 1 / (b * b * b); }
  auto fill = [&](double H, double r2) {
    s[0] = 0; double g = h, h3 = 1 / (H * H * H);
    for (int i = 0; i < n; ++i) {
      s[i + 1] = s[i] + 1 / std::cbrt(1 / (g * g * g) + back[i] + h3);
      if (i >= 4) g *= i < n1 ? r : r2;
    }
    return s[n];
  };
  if (fill(1e30, rm) > L) {
    double lo = h / 10, hi = 1e6;
    for (int it = 0; it < 70 && hi > lo * (1 + 1e-15); ++it) { double m = std::sqrt(lo * hi); (fill(m, rm) < L ? lo : hi) = m; }
  } else {
    double lo = rm, hi = 4;
    if (fill(1e30, hi) < L) throw std::runtime_error("two_sided: cannot reach the length " + std::to_string(L) + " with first cell " + std::to_string(h * 1e6) + "e-6, end cell " + std::to_string(e) + ", most " + std::to_string(fill(1e30, hi)));
    for (int it = 0; it < 100; ++it) { double m = 0.5 * (lo + hi); (fill(1e30, m) < L ? lo : hi) = m; }
  }
  double f = L / s[n];
  for (auto& v : s) v *= f;
  s[n] = L;
  return s;
}

// Solves the closed tridiagonal system a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = r[i] (Sherman-Morrison).
Vec cyclic(const Vec& a, Vec b, const Vec& c, const Vec& r) {
  const int n = int(b.size()); double g = -b[0], al = c[n - 1], be = a[0];
  b[0] -= g; b[n - 1] -= al * be / g;
  auto tri = [&](Vec x) {
    Vec q(n); double p = b[0]; x[0] /= p;
    for (int i = 1; i < n; ++i) { q[i] = c[i - 1] / p; p = b[i] - a[i] * q[i]; x[i] = (x[i] - a[i] * x[i - 1]) / p; }
    for (int i = n - 1; i-- > 0;) x[i] -= q[i + 1] * x[i + 1];
    return x;
  };
  Vec u(n); u[0] = g; u[n - 1] = al;
  Vec x = tri(r), z = tri(u); double f = (x[0] + be * x[n - 1] / g) / (1 + z[0] + be * z[n - 1] / g);
  for (int i = 0; i < n; ++i) x[i] -= f * z[i];
  return x;
}

// One shell: the reference body's meridian moved outward by d. U is a running table index with a fraction.
struct Shell {
  const ReferenceBody& b; double d;
  static constexpr int N0 = 1500, N1 = 400, N = 2 * N0 + N1;
  static constexpr double l0 = -20;                    // log of the smallest angle in the table
  Vec m, arc;
  Shell(const ReferenceBody& r, double dist) : b(r), d(dist), m(N + 1), arc(N + 1) {
    P2_ p = pos(0);
    for (int i = 1; i <= N; ++i) {
      P2_ q = pos(i); double ds = std::hypot(q.x - p.x, q.r - p.r);
      m[i] = m[i - 1] + (std::abs(q.r / p.r - 1) < 1e-9 ? ds / q.r : ds / (q.r - p.r) * std::log(q.r / p.r));
      arc[i] = arc[i - 1] + ds; p = q;
    }
  }
  struct P2_ { double x, r; };
  static constexpr double l1() { return 0.45158270528945486; }   // log(pi/2)
  P2_ pos(double U) const { return pos_at(b, d, U); }
  static P2_ pos_at(const ReferenceBody& b, double d, double U) {
    if (U <= N0 || U >= N0 + N1) {
      bool nose = U <= N0; double l = nose ? U : N - U, a = std::exp(l0 + (l1() - l0) * l / N0), A = nose ? b.Ln : b.La;
      if (l >= N0) a = M_PI / 2;
      double c = std::cos(a), s = std::sin(a), nx = c / A, nr = s / b.R, q = std::hypot(nx, nr), one = 2 * std::sin(a / 2) * std::sin(a / 2);
      double x = A * one - d * nx / q;
      return {nose ? x : b.length() - x, b.R * s + d * nr / q};
    }
    return {b.Ln + b.Lc * (U - N0) / N1, b.R + d};
  }
  double at_m(double v) const {
    double sl = (l1() - l0) / N0;
    if (v <= m[0]) return (v - m[0]) / sl;
    if (v >= m[N]) return N + (v - m[N]) / sl;
    size_t i = size_t(std::upper_bound(m.begin(), m.end(), v) - m.begin()) - 1; i = std::min(i, size_t(N - 1));
    return i + (v - m[i]) / (m[i + 1] - m[i]);
  }
  double m_at(double U) const {
    double sl = (l1() - l0) / N0;
    if (U <= 0) return m[0] + U * sl;
    if (U >= N) return m[N] + (U - N) * sl;
    int i = std::min(int(U), N - 1); return m[i] + (U - i) * (m[i + 1] - m[i]);
  }
  double at_arc(double v) const {
    size_t i = size_t(std::upper_bound(arc.begin(), arc.end(), v) - arc.begin()); i = std::clamp(i, size_t(1), size_t(N)) - 1;
    return i + (v - arc[i]) / (arc[i + 1] - arc[i]);
  }
  double lift(double x) const { return b.axis(x - b.x0) * std::exp(-d * d / 9); }     // the bent axis straightens with distance
  Vec3 at(double U, double th) const { P2_ p = pos(U); double x = p.x + b.x0; return {x, p.r * std::cos(th), p.r * std::sin(th) + lift(x)}; }
  // Outward normal of the reference body at U, without the bend of the axis.
  Vec3 normal(double U, double th) const {
    P2_ p = pos(U); Shell::P2_ q = Shell::pos_at(b, d + 1, U); double x = q.x - p.x, r = q.r - p.r; return {x, r * std::cos(th), r * std::sin(th)};
  }
  Vec3 at(Cx zeta, double m0) const { Cx w = std::log((1.0 + zeta) / (1.0 - zeta)); return at(at_m(w.real() + m0), w.imag()); }
  // Signed distance of p to the reference body, and the table index of its foot.
  double foot(const Vec3& world, double& U) const {
    const Vec3 p{world.x - b.x0, world.y, world.z - lift(world.x)};
    double r = std::hypot(p.y, p.z);
    if (p.x >= b.Ln && p.x <= b.Ln + b.Lc) { U = N0 + (p.x - b.Ln) / b.Lc * N1; return r - b.R; }
    bool nose = p.x < b.Ln; double A = nose ? b.Ln : b.La, X = nose ? b.Ln - p.x : p.x - b.Ln - b.Lc;
    double lo = 0, hi = M_PI / 2;
    double t = std::atan2(r / b.R, std::max(X, 0.0) / A);
    for (int it = 0; it < 80; ++it) {                    // Newton, kept inside a shrinking bracket
      double c = std::cos(t), s = std::sin(t), AR = A * A - b.R * b.R, f = AR * c * s - X * A * s + r * b.R * c;
      (f > 0 ? lo : hi) = t;
      double t1 = t - f / (AR * (c * c - s * s) - X * A * c - r * b.R * s);
      if (!(t1 > lo && t1 < hi)) t1 = 0.5 * (lo + hi);
      bool done = std::abs(t1 - t) <= 1e-16 * t; t = t1;
      if (done || hi - lo <= 1e-17 * hi) break;
    }
    double nx = std::cos(t) / A, nr = std::sin(t) / b.R, q = std::hypot(nx, nr);
    double l = (std::log(t) - l0) / (l1() - l0) * N0; U = nose ? l : N - l;
    return ((X - A * std::cos(t)) * nx + (r - b.R * std::sin(t)) * nr) / q;
  }
};

// Points moved along a line: arc length of its points, and the point at any arc length (cubic, slopes from the neighbours).
struct Line {
  const std::vector<Vec3>& p; Vec s;
  explicit Line(const std::vector<Vec3>& q) : p(q), s(q.size()) { for (size_t j = 1; j < p.size(); ++j) s[j] = s[j - 1] + norm(sub(p[j], p[j - 1])); }
  Vec3 slope(size_t j) const {
    const size_t e = p.size() - 1;
    if (j == 0) return add({0, 0, 0}, sub(p[1], p[0]), 1 / (s[1] - s[0]));
    if (j == e) return add({0, 0, 0}, sub(p[e], p[e - 1]), 1 / (s[e] - s[e - 1]));
    double a = s[j] - s[j - 1], b = s[j + 1] - s[j];
    return add(add({0, 0, 0}, sub(p[j], p[j - 1]), b / (a * (a + b))), sub(p[j + 1], p[j]), a / (b * (a + b)));
  }
  Vec3 at(double v) const {
    size_t l = size_t(std::clamp(long(std::upper_bound(s.begin(), s.end(), v) - s.begin()) - 1, 0L, long(p.size()) - 2));
    double D = s[l + 1] - s[l], t = (v - s[l]) / D; Vec3 a = slope(l), b = slope(l + 1);
    return add(add(add(p[l], sub(p[l + 1], p[l]), t * t * (3 - 2 * t)), a, D * t * (1 - t) * (1 - t)), b, D * t * t * (t - 1));
  }
};

// ---- the shock on the upper surface, level display ----
// Read from the pressure of the fine run runs/crm_wb_v2/fine/gpu_a355 (CL 0.5): x as a fraction of the local chord over y / tip.
struct WingShock {
  Vec eta{0.10, 0.144, 0.171, 0.210, 0.272, 0.383, 0.571, 0.807, 0.935, 1}, x{0.69, 0.670, 0.661, 0.642, 0.622, 0.595, 0.534, 0.476, 0.409, 0.375};   // first and last carried on by eye
  double cell = 0.0031, cell_tip = 0.0055, ahead = 0.055, behind = 0.035, slope = 0.10, nose = 0.0008;     // cells and half widths, local chords; growth per cell
  double line(double v) const { size_t q = 1; while (q + 1 < eta.size() && eta[q] < v) ++q; return x[q - 1] + std::clamp((v - eta[q - 1]) / (eta[q] - eta[q - 1]), 0.0, 1.0) * (x[q] - x[q - 1]); }
  double at(double v) const { double a = 0, b = 0; for (int q = -8; q <= 8; ++q) { const double w = std::exp(-q * q / 16.0); a += w * line(std::clamp(v + 0.012 * q, 0.10, 1.0)); b += w; } return a / b; }
  // Arc fractions of the nodes at span fraction v; frac turns x/c into arc fraction. The largest cell is solved for.
  Vec nodes(double v, int side, const std::function<double(double)>& frac) const {
    const double c = cell + (cell_tip - cell) * smooth01((v - 0.86) / 0.14), xs = at(v), a = frac(xs - ahead), b = frac(xs + behind);
    return by_size([&](double t, double H) { return std::min({nose + 0.13 * t, 0.00045 + 0.13 * (1 - t), H, c + slope * std::max({0.0, a - t, t - b})}); }, 1, side, 4.5e-4);
  }
};

struct Builder {
  const Airplane& plane; const WingSurface& wing; ReferenceBody body; Size S; Tune tune;
  int ni, nj, nk, hb, lc, half;                        // points; half base; node of the lower corner; half of nodes around
  double tip, root;                                    // span of the tip; of the wing-body line, negative if it must be found
  std::vector<Vec> stab[2]; Vec sy;                    // section parameter of the nodes at stations sy, upper and lower side
  std::unique_ptr<RoundTip> round;                     // null: flat tip
  Vec d; double d_tip = 0;
  Grid g; std::vector<double> flux;
  std::vector<int> only;                               // developer option: build just these shells (0-based)
  int corner_node[2] = {-1, -1}; double corner_shift[2] = {0, 0};   // nodes put on the corners of the tail edge

  static Size size_of(const std::string& level) {
    for (auto& l : kLevels) if (level == l.name) return l.n;
    if (level == "display") return kDisplay;
    throw std::runtime_error("unknown level " + level);
  }
  Builder(const Airplane& p, const std::string& name, const std::string& level, const Tune& t, const Size* own = nullptr)
      : plane(p), wing(p.wing()), body(p.body()), S(own ? *own : size_of(level)), tune(t) {
    for (auto [key, v] : std::initializer_list<std::pair<const char*, int*>>{{"SIDE", &S.side}, {"NJ", &S.nj}, {"KIN", &S.kin}, {"KOUT", &S.kout}, {"RING", &S.ring}, {"HALF", &S.half}, {"BASE", &S.base}}) if (T(key) > 0) *v = int(T(key));
    hb = S.base / 2; lc = S.half - hb; half = S.side + hb; ni = 2 * half + 1; nj = S.nj + 1; nk = S.kin + S.kout + 1;
    tip = wing.y_tip(); root = p.y_root();
    g.case_name = name; g.level = level; g.first_cell = S.h;
    // Fractions of arc length from the nose. The upper side has a fine band where the shock is expected; near the tip both
    // sides are alike, because opposite nodes face each other across the cap.
    auto cells = [&](double fine) {
      return resample(by_size([fine](double s, double H) {
        double shock = fine > 0 ? 1 - fine * smooth01((s - 0.36) / 0.1) * smooth01((0.74 - s) / 0.1) : 1 - 0.35 * smooth01((s - 0.08) / 0.12) * smooth01((0.75 - s) / 0.15);
        return std::min({0.00093 + 0.15 * s, 0.0006 + 0.15 * (1 - s), H * shock}); }, 1, kSide, 6e-4), S.side);
    };
    const bool crm = p.cap() != nullptr; const Vec plain = cells(0), band = crm ? cells(0.75) : plain;
    const int ny = 61, q = 2000; const double y0 = std::max(root, 0.0);
    for (int k = 0; k < ny; ++k) sy.push_back(y0 + (tip - y0) * k / (ny - 1));
    for (int sd : {0, 1}) for (double y : sy) {
      const double w = sd ? 1 : smooth01((y - tip + 0.6) / 0.5);
      const bool follow = level == "display" && name == "crm_wb";    // not for the sections of the tail
      Vec L(q + 1), o; double sg = sd ? -1 : 1; Vec3 a = wing.section(y, 0);
      for (int m = 1; m <= q; ++m) { Vec3 b = wing.section(y, sg * m / q); L[m] = L[m - 1] + norm(sub(b, a)); a = b; }
      Vec own_nodes;                                       // level display: the upper side follows the shock, the lower side joins it near the tip
      if (follow) {
        Vec X(q + 1), F(q + 1); double most = 0; const double x0 = wing.section(y, 0).x, chord = wing.section(y, 1).x - x0; Vec3 c = wing.section(y, 0);
        for (int m = 1; m <= q; ++m) { const Vec3 e = wing.section(y, double(m) / q); F[m] = F[m - 1] + norm(sub(e, c)); X[m] = most = std::max(most, (e.x - x0) / chord); c = e; }
        auto frac = [&](double x) { size_t m = size_t(std::lower_bound(X.begin(), X.end() - 1, x) - X.begin()); m = std::max<size_t>(m, 1); const double f = X[m] > X[m - 1] ? (x - X[m - 1]) / (X[m] - X[m - 1]) : 0; return (F[m - 1] + f * (F[m] - F[m - 1])) / F[q]; };
        WingShock sh; if (T("NOSE") > 0) sh.nose = T("NOSE"); own_nodes = sh.nodes(y / tip, S.side, frac);
        if (sd) { const double z = smooth01((y - tip + 0.9) / 0.8); for (int n = 0; n <= S.side; ++n) own_nodes[n] = plain[n] + z * (own_nodes[n] - plain[n]); }
      }
      for (int n = 0, m = 0; n <= S.side; ++n) {
        double t = (follow ? own_nodes[n] : band[n] + w * (plain[n] - band[n])) * L[q]; while (m < q - 1 && L[m + 1] < t) ++m;
        int b = std::clamp(m - 1, 0, q - 3); double wt[4], u = 0; SampledWing::weights(&L[b], t, wt);
        for (int c = 0; c < 4; ++c) u += wt[c] * (b + c) / q;
        o.push_back(n == 0 ? 0 : n == S.side ? sg : sg * u);
      }
      stab[sd].push_back(o);
    }
    if (plane.cap()) {
      std::vector<Vec3> e; Vec prm;
      for (int i = 0; i < ni - 1; ++i) { e.push_back(W(i, tip)); prm.push_back(param(i, tip)); }
      round = std::make_unique<RoundTip>(wing, *plane.cap());
      round->late = T("LF"); round->setup(e, lc, S.base, prm);
    }
  }
  bool root_only = false;                                 // trial: block 1 only
  bool tip_only = false;                                  // trial: leave block 1 out, so that coarse stays below 1 M cells
  double T(const char* n) const { return tune.at(n); }
  // Section parameter of node i at span y; nodes on the base give +-1.
  double param(int i, double y) const {
    i %= ni - 1;
    auto side = [&](int sd, int n) {
      if (n == 0 || n == S.side) return n ? (sd ? -1.0 : 1.0) : 0.0;
      int k = std::clamp(int((y - sy[0]) / (tip - sy[0]) * double(sy.size() - 1)) - 1, 0, int(sy.size()) - 4); double w[4], s = 0;
      SampledWing::weights(&sy[k], y, w);
      for (int c = 0; c < 4; ++c) s += w[c] * stab[sd][k + c][n];
      return s;
    };
    if (i <= lc) return side(1, S.side - lc + i);
    if (i < lc + S.base) return 1;
    if (i <= half + S.half) return side(0, half + S.half - i);
    return side(1, i - half - S.half);
  }
  // Wing point of node i at span y; the node keeps its arc fraction.
  Vec3 W(int i, double y) const {
    i %= ni - 1;
    if (i > lc && i < lc + S.base) { Vec3 a = wing.section(y, -1), b = wing.section(y, 1); return add(a, sub(b, a), double(i - lc) / S.base); }
    return wing.section(y, param(i, y));
  }
  // Wing node i carried on beyond both ends: past the tip along the sheet that bounds the tip blocks, and into the body, where the
  // wing does not exist but the reference body may lie deeper than the real one.
  Vec3 ray(int i, double y) const {
    i %= ni - 1;
    if (y > tip) { if (round) return round->opening(i, y - tip); Vec3 p = W(i, tip); p.y = y; return p; }
    if (root >= 0 && y < root) {
      const double h = 0.02, fade = 0.05; Vec3 a = W(i, root), t = add({0, 0, 0}, sub(W(i, root + h), a), 1 / h); double q = fade * std::expm1((y - root) / fade);
      return {a.x + q * t.x, a.y + (y - root), a.z + q * t.z};
    }
    return W(i, y);
  }

  double cross_y(const Shell& sh, int i, double lo) const {
    double U, hi = std::max(lo, 0.05), step = 0.05 + 0.2 * sh.d;
    while (sh.foot(ray(i, hi), U) < sh.d) { lo = hi; hi += step; step *= 1.5; if (hi > 1e4) throw std::runtime_error("wing node never reaches the shell"); }
    for (int it = 0; it < 90 && hi - lo > 1e-16 * hi; ++it) { double m = 0.5 * (lo + hi); (sh.foot(ray(i, m), U) < sh.d ? lo : hi) = m; }
    return 0.5 * (lo + hi);
  }
  // Wing-body line: span position where node i meets the real fuselage.
  double root_y(int i) const {
    if (root >= 0) return root;
    auto in = [&](double y) { Vec3 p = W(i, y); auto q = plane.fuselage().project(p); return dot(sub(p, q.point), plane.fuselage().normal(q.u, q.v)) < 0; };
    double lo = 0, hi = 0.1; while (in(hi)) { lo = hi; hi += 0.1; if (hi > tip) throw std::runtime_error("no wing-body line"); }
    for (int it = 0; it < 60; ++it) { double m = 0.5 * (lo + hi); (in(m) ? lo : hi) = m; }
    return 0.5 * (lo + hi);
  }
  // Where the straight line from a along v meets the fuselage. The nearest point is not used, because it crowds many points
  // onto the sharp tail edge. steady, with weight w: a normal to use instead of the local one, for the wing's trailing-edge
  // corner, where NASA's fairing rounds off and folds by up to 9e-5.
  Vec3 cast(const Vec3& a, const Vec3& v, const Vec3& steady = {}, double w = 0) const {
    double t = 0; Surface3::Projection q{};
    for (int it = 0; it < 40; ++it) {
      Vec3 p = add(a, v, t); q = plane.fuselage().project(p);
      if (q.distance < 1e-14) break;
      Vec3 n = plane.fuselage().normal(q.u, q.v); if (w > 0) n = add(add({0, 0, 0}, n, 1 - w), steady, w); double c = dot(v, n); c = std::copysign(std::max(std::abs(c), 0.15), c);
      double st = std::clamp(dot(sub(q.point, p), n) / c, -0.1, 0.1); t += it < 12 ? st : 0.5 * st;
      if (std::abs(st) < 1e-14) break;
    }
    return plane.fuselage().project(add(a, v, t)).point;
  }
  static double layers(double h, double r) { return 5 + std::log1p(kLayer * (r - 1) / h) / std::log(r); }     // cells up to kLayer
  static void parallel(int count, const std::function<void(int)>& f) {
    std::atomic<int> next{0}; std::vector<std::thread> th; std::atomic<bool> bad{false}; std::string why;
    static const int threads = [] { const char* e = std::getenv("MESH_THREADS"); return std::clamp(e ? std::atoi(e) : 4, 1, 4); }();
    for (int t = 0; t < threads; ++t) th.emplace_back([&] {
      try { for (int k; (k = next++) < count && !bad;) f(k); } catch (const std::exception& e) { if (!bad.exchange(true)) why = e.what(); }
    });
    for (auto& t : th) t.join();
    if (bad) throw std::runtime_error(why);
  }

  void run() {
    const double tBETA = T("BETA"), tKAPPA = T("KAPPA"), tKAPD = T("KAPD"), tPOLE = T("POLE"), tPOLD = T("POLD"), tTAIL = T("TAIL"), tTLEN = T("TLEN"),
                 tSLIDE = T("SLIDE"), tENDS = T("ENDS"), tLAND = T("LAND"), tSTILL = T("STILL"), tFREE = T("FREE");
    const double tHN = T("HN"), tHT = T("HT"), tHG = T("HG"), tHL = T("HL"), tHJ = T("HJ"), tHS = T("HS"), tHD = T("HD"), level = S.h / 5.3e-6;
    const int tPASSES = int(T("PASSES")), tSMOOTH = int(T("SMOOTH")), tROUNDS = int(T("ROUNDS"));
    // Distance of the tip section from the reference body fixes the shell of the tip plane.
    Shell s0(body, 0); double U, lo = 1e9, hi = -1e9;
    for (int i = 0; i < ni - 1; ++i) { double v = s0.foot(W(i, tip), U); lo = std::min(lo, v); hi = std::max(hi, v); }
    d_tip = 0.5 * (lo + hi);
    Vec in = two_sided(S.h, kGrow, d_tip, 1.2 * S.h, 1.45, S.kin, int(layers(S.h, kGrow)), kGrowOut);
    if (T("RE") > 0) in = two_sided(S.h, kGrow, d_tip, 1.2 * S.h, T("RE"), S.kin, int(layers(S.h, kGrow)), kGrowOut);
    Vec out = two_sided(S.h, kGrowCap, far, 1e30, 1.1, S.kout, int(layers(S.h, kGrowCap)), kGrowOut);
    d.resize(nk);
    for (int k = 0; k <= S.kin; ++k) d[k] = in[k];
    for (int k = 1; k <= S.kout; ++k) d[S.kin + k] = d_tip + out[k];
    Block A(ni, nj, nk);
    flux.assign(34, 1);
    // Mesh lines are solved on a few key shells only. Mesh shells are as close as 5e-6, so the tracing error of two separate
    // solutions would fold them. Between keys the positions, scaled by 1 + distance, are splined and put back on the shell.
    const int nin = 17, nout = 17, nkey = nin + nout;     // keys 0..nin-1 up to the tip shell, the rest from there on
    const double xm = body.x0 + 0.5 * body.length(), grow = 0.3, tmax = std::log(1 + far / grow);
    std::vector<std::vector<Vec3>> keyp(nkey);
    const auto tail = plane.tail_edge();
    // Places on the symmetry line, counted from the tail tip of the reference body, that land on the corners of the tail edge.
    double corner_at[2] = {0, 0};
    if (!tail.empty()) for (int low : {0, 1}) {
      double a = 0, b = 0.4, L = s0.arc.back();
      for (int it = 0; it < 45; ++it) {
        double m = 0.5 * (a + b), u = s0.at_arc(L - m); Vec3 p = s0.at(u, low ? -M_PI / 2 : M_PI / 2), v = s0.normal(u, low ? -M_PI / 2 : M_PI / 2); p.y = v.y = 0;
        Vec3 r = cast(p, v); (r.x > tail[0].x - 1e-7 ? a : b) = m;
      }
      corner_at[low] = 0.5 * (a + b);
    }
    auto key = [&](int kk) {
      const double dd = kk < nin ? d_tip * kk / (nin - 1) : d_tip + grow * (std::exp(tmax * (kk - nin) / (nout - 1)) - 1);
      Shell sh(body, dd);
      int n = ni - 1; std::vector<Vec3> P(n); std::vector<Cx> w(n), o(n); Vec me(n), th(n);
      double mmin = 1e9, mmax = -1e9;
      for (int i = 0; i < n; ++i) {
        // Past the tip the wing goes on along y, on the tip shell itself both keys share one solution.
        double u; P[i] = ray(i, cross_y(sh, i, 0)); sh.foot(P[i], u);
        me[i] = sh.m_at(u); th[i] = std::atan2(P[i].z - sh.lift(P[i].x), P[i].y);
        mmin = std::min(mmin, me[i]); mmax = std::max(mmax, me[i]);
      }
      double m0 = 0.5 * (mmin + mmax);
      for (int i = 0; i < n; ++i) w[i] = std::tanh(0.5 * Cx(me[i] - m0, th[i]));
      // Symmetry line: tail tip opposite the middle of the base, nose tip opposite the leading edge.
      double L = sh.arc.back();
      // Points along it. A share tBETA follows the density at which lines would arrive squarely; that leaves almost none for
      // the nose and tail. The rest falls off as exp(-tKAPPA m) away from the wing: the lines still to land share the girth of
      // the body, so this makes them arrive at the constant angle atan(tKAPPA pi / 2). Slower decay gives grazing lines.
      std::vector<Cx> mid; Vec qn = FieldLines::grounded(w, mid); Vec a[2];
      for (int low : {0, 1}) {
        const int M = 3000; Vec sa(M + 1), c1(M + 1), c2(M + 1); double psi0 = 0, g0 = 0;
        for (int v = 0; v <= M; ++v) {
          double t = double(v) / M; sa[v] = L * t;
          Cx z = v == 0 ? Cx(1, 0) : v == M ? Cx(-1, 0) : std::tanh(0.5 * Cx(sh.m_at(sh.at_arc(L - sa[v])) - m0, (low ? -1 : 1) * M_PI / 2));
          double psi = std::abs(std::arg(z)), den = 0; if (v == M) psi = M_PI;
          for (int i = 0; i < n; ++i) den += qn[i] * (1 - std::norm(mid[i])) / std::norm(z - mid[i]);
          if (v) {
            double x = 0.5 * (sa[v] + sa[v - 1]);
            c1[v] = c1[v - 1] + 0.5 * (den + g0) * (psi - psi0);
            double u = sh.at_arc(L - x), mx = sh.m_at(u), out = std::max({0.0, mmin - mx, mx - mmax});
            c2[v] = c2[v - 1] + (sa[v] - sa[v - 1]) / (sh.pos(u).r + tPOLE + tPOLD * dd) * std::exp(-(tKAPPA + (tKAPD - tKAPPA) * dd / (dd + 0.3)) * out) * (1 + tTAIL * std::exp(-x / (tTLEN * (1 + dd))));
          }
          psi0 = psi; g0 = den;
        }
        for (int v = 0; v <= M; ++v) c1[v] = tBETA * c1[v] / c1[M] + (1 - tBETA) * c2[v] / c2[M];
        if (tHN > 0) {
          // Nose and tail get a number of cells of their own: length tHN at the nose point and tHT at the corner of the tail edge,
          // growing by tHG per unit of distance and fading out farther in. The lines left over follow the shares above.
          Vec e(M + 1); const double c0 = tail.empty() ? 0 : corner_at[low] * std::exp(-dd), hn = level * tHN + tHD * dd, ht = level * tHT + tHD * dd, hg = level * tHG;
          for (int v = 1; v <= M; ++v) {
            const double x = 0.5 * (sa[v] + sa[v - 1]), t = std::max(0.0, x - c0), q = L - x;
            e[v] = e[v - 1] + (sa[v] - sa[v - 1]) * (std::exp(-t / tHL) / (ht + hg * t) + std::exp(-q / tHL) / (hn + hg * q));
          }
          const double share = std::min(1.0, 0.6 * half / e[M]);
          for (int v = 0; v <= M; ++v) c1[v] = share * e[v] / half + (1 - share * e[M] / half) * c1[v];
        }
        Vec& al = a[low]; al.resize(half + 1);
        for (int c = 0, v = 0; c <= half; ++c) {
          double t = double(c) / half; while (v + 2 <= M && c1[v + 1] < t) ++v;
          al[c] = sa[v] + (sa[v + 1] - sa[v]) * std::clamp((t - c1[v]) / (c1[v + 1] - c1[v]), 0.0, 1.0);
        }
        if (!tail.empty()) {                               // at the body one node sits exactly on the corner of the tail edge
          int& c0 = corner_node[low];
          if (kk == 0) {
            c0 = 1; for (int c = 1; c < half / 2; ++c) if (std::abs(al[c] - corner_at[low]) < std::abs(al[c0] - corner_at[low])) c0 = c;
            corner_shift[low] = corner_at[low] - al[c0];
          }
          for (int c = 1; c < half; ++c) al[c] += corner_shift[low] * std::exp(-dd * dd / 0.09) * (c <= c0 ? double(c) / c0 : 1 - smooth01((c - c0) / 12.0));
        }
      }
      std::vector<Vec3> O(n);
      for (int c = 0; c <= half; ++c) for (int sg : {1, -1}) {   // c = 0 tail
        int i = (sg > 0 ? S.half + c : S.half - c + n) % n;
        double u = sh.at_arc(L - a[sg < 0][c]);
        O[i] = sh.at(u, sg * M_PI / 2); O[i].y = 0;
        o[i] = std::tanh(0.5 * Cx(sh.m_at(u) - m0, sg * M_PI / 2));
        if (c == 0) { o[i] = 1; double x = body.x0 + body.length() + dd; O[i] = {x, 0, sh.lift(x)}; }
        if (c == half) { o[i] = -1; O[i] = {body.x0 - dd, 0, sh.lift(body.x0 - dd)}; }
      }
      FieldLines fl(w, o); flux[kk] = fl.min_flux() * n;
      struct Track { std::vector<Cx> z, dz; Vec s, t, js; };
      std::vector<Track> tr(n);
      // Last cell of a line at the symmetry plane: shorter where it lands near the nose or the tail.
      auto line_end = [&](int i) {
        if (!(tHN > 0)) return 0.04;
        const double a = norm(sub(O[i], O[(S.half + half) % n])), b = norm(sub(O[i], O[S.half]));
        return std::min({level * (tHN * tHJ + tHS * a), level * (tHT * tHJ + tHS * b), 0.04 * level});
      };
      // Arc lengths on the shell, tangents for cubic interpolation in the disc, and the wished places of the points.
      auto measure = [&](int i) {
        auto& [z, dz, s, t, js] = tr[i];
        size_t q = z.size();
        std::vector<Vec3> x(q); s.assign(q, 0); t.assign(q, 0); dz.resize(q);
        x[0] = P[i]; x[q - 1] = O[i];
        for (size_t l = 1; l + 1 < q; ++l) x[l] = sh.at(z[l], m0);
        for (size_t l = 1; l < q; ++l) { s[l] = s[l - 1] + norm(sub(x[l], x[l - 1])); t[l] = t[l - 1] + std::abs(z[l] - z[l - 1]); }
        for (size_t l = 1; l + 1 < q; ++l) {
          double a1 = t[l] - t[l - 1], a2 = t[l + 1] - t[l];
          dz[l] = ((z[l] - z[l - 1]) / a1 * a2 + (z[l + 1] - z[l]) / a2 * a1) / (a1 + a2);
        }
        dz[0] = (z[1] - z[0]) / (t[1] - t[0]); dz[q - 1] = (z[q - 1] - z[q - 2]) / (t[q - 1] - t[q - 2]);
        Vec3 nw = cross(sub(P[(i + 1) % n], P[(i + n - 1) % n]), sub(ray(i, P[i].y + 1e-3), ray(i, P[i].y - 1e-3))), tj = sub(x[1], x[0]);
        double c = std::clamp(std::abs(dot(nw, tj)) / (norm(nw) * norm(tj)), 0.6, 1.0);
        js = two_sided(S.h / c, kGrow, s[q - 1], line_end(i) + 0.06 * dd, 1.12, S.nj, int(layers(S.h, kGrow)), kGrowOut);
      };
      auto disc = [&](int i, double v0) {
        const Track& a = tr[i]; const int q = int(a.s.size());
        int l = std::clamp(int(std::upper_bound(a.s.begin(), a.s.end(), v0) - a.s.begin()) - 1, 0, q - 2);
        double v = (v0 - a.s[l]) / (a.s[l + 1] - a.s[l]), D = a.t[l + 1] - a.t[l];
        return (1 + 2 * v) * (1 - v) * (1 - v) * a.z[l] + v * (1 - v) * (1 - v) * D * a.dz[l] + v * v * (3 - 2 * v) * a.z[l + 1] + v * v * (v - 1) * D * a.dz[l + 1];
      };
      for (int i = 0; i < n; ++i) { tr[i].z = fl.line(i, tLAND); measure(i); }
      if (tROUNDS > 0) {
        std::vector<Cx> z(size_t(n) * nj);
        for (int i = 0; i < n; ++i) for (int j = 0; j < nj; ++j) z[i + size_t(n) * j] = j == 0 ? w[i] : j == nj - 1 ? o[i] : disc(i, tr[i].js[j]);
        const double free = tFREE * (1 + dd);
        spread(z, n, nj, [&](int i, int j) { double v = free / tr[i].js[j]; return v * v * v; }, tROUNDS);
        for (int i = 0; i < n; ++i) { tr[i].z.resize(nj); for (int j = 0; j < nj; ++j) tr[i].z[j] = z[i + size_t(n) * j]; measure(i); }
      }
      // Point at arc length v on line i, before the corrections.
      auto on_line = [&](int i, double v0) { return sh.at(disc(i, v0), m0); };
      // Neighbouring lines have different lengths, so equal steps along them give slanted j lines where the lines run close
      // together. Slide the points along their lines: least squares between square cells and the wished spacing.
      // The shifts are smoothed along the line and may shrink no cell by more than 30% per pass.
      for (int pass = 0; pass < tPASSES; ++pass) {
       std::vector<Vec> shift(n, Vec(nj));
       for (int j = 1; j + 1 < nj; ++j) {
        std::vector<Vec3> p(n), tn(n); Vec A1(n), B(n), C1(n), R(n);
        for (int i = 0; i < n; ++i) { double v = tr[i].js[j], e = 1e-3 * std::min(v, tr[i].s.back() - v); p[i] = on_line(i, v); tn[i] = sub(on_line(i, v + e), on_line(i, v - e)); tn[i] = add({0, 0, 0}, tn[i], 1 / norm(tn[i])); }
        for (int i = 0; i < n; ++i) {
          double L1 = tr[i].s.back(), v = tr[i].js[j], a1 = tSLIDE * v * v / (v + 0.03) * (L1 - v) / L1 * (L1 - v) / (L1 - v + tENDS); B[i] += 1 / (a1 * a1);
          int m = (i + 1) % n; Vec3 e = sub(p[m], p[i]), tm = add(tn[i], tn[m]); double nt = norm(tm);
          double o = nt > 0 ? dot(e, tm) / nt : 0, h2 = std::max(dot(e, e) - o * o, 1e-4 * dot(e, e)), f = 1 / h2;
          B[i] += f; B[m] += f; C1[i] = -f; A1[m] = -f; R[i] += o * f; R[m] -= o * f;     // minimise (o + ds_m - ds_i)^2 / h2
        }
        Vec ds = cyclic(A1, B, C1, R);
        for (int i = 0; i < n; ++i) shift[i][j] = ds[i];
       }
       for (int i = 0; i < n; ++i) {
        Vec& e = shift[i]; Vec& v = tr[i].js;
        for (int m = 0; m < tSMOOTH; ++m) { double b = 0; for (int j = 1; j + 1 < nj; ++j) { double c = 0.25 * b + 0.5 * e[j] + 0.25 * e[j + 1]; b = e[j]; e[j] = c; } }
        for (int j = 1; j + 1 < nj; ++j) e[j] = std::max(e[j], e[j - 1] - 0.3 * (v[j] - v[j - 1]));
        for (int j = nj - 2; j > 0; --j) e[j] = std::min(e[j], e[j + 1] + 0.3 * (v[j + 1] - v[j]));
        for (int j = 1; j + 1 < nj; ++j) v[j] += e[j];
       }
      }
      for (int i = 0; i < n; ++i) for (int j = 1; j < nj; ++j) if (!(tr[i].js[j] > tr[i].js[j - 1])) throw std::runtime_error("points out of order on line " + std::to_string(i + 1) + " of key shell " + std::to_string(kk + 1));
      keyp[kk].resize(size_t(n) * nj);
      for (int i = 0; i < n; ++i) for (int j = 0; j < nj; ++j) {
        Vec3 p = j == 0 ? P[i] : j == nj - 1 ? O[i] : on_line(i, tr[i].js[j]);
        keyp[kk][i + size_t(n) * j] = {(p.x - xm) / (1 + dd), p.y / (1 + dd), (p.z - sh.lift(p.x)) / (1 + dd)};
      }
    };
    // Weights of the keys for a cubic spline with natural-free (not-a-knot) ends at position v among m equally spaced keys.
    auto weights = [](int m, double v) {
      Vec w(m); int c = std::clamp(int(v), 0, m - 2); double q = v - c, p = 1 - q;
      Vec row(m); row[c] = (p * p * p - p) / 6; row[c + 1] = (q * q * q - q) / 6;   // times second derivatives
      Vec At(size_t(m) * m);                                                     // transposed system for the second derivatives
      auto a = [&](int i, int j) -> double& { return At[size_t(j) * m + i]; };
      a(0, 0) = 1; a(0, 1) = -2; a(0, 2) = 1; a(m - 1, m - 1) = 1; a(m - 1, m - 2) = -2; a(m - 1, m - 3) = 1;
      for (int i = 1; i + 1 < m; ++i) { a(i, i - 1) = 1; a(i, i) = 4; a(i, i + 1) = 1; }
      solve(At, row);
      w[c] = p; w[c + 1] = q;
      for (int i = 1; i + 1 < m; ++i) { w[i - 1] += 6 * row[i]; w[i] -= 12 * row[i]; w[i + 1] += 6 * row[i]; }
      return w;
    };
    // The points move fast along the body with the distance near nose and tail. Reading the keys at a distance that starts with
    // zero slope makes the k lines leave the body at right angles.
    auto still = [tSTILL](double v) { return v * v / (v + tSTILL); };
    const int n = ni - 1; const auto& skin = plane.fuselage();
    const bool quick = only == std::vector<int>{0};        // the body shell alone needs one key only
    if (quick) for (auto& q : keyp) q.resize(size_t(n) * nj);
    key(0);                                                // first, because it chooses the nodes on the tail corners
    if (!quick) parallel(nkey - 1, [&](int k) { key(k + 1); });
    const double eps = 1e-5, bend = T("BEND");
    Vec y0(n), yr(n), rate(n);
    Shell se(body, eps);
    auto lead = [&](double dist) { return dist * std::exp(-dist * dist / (bend * bend)); };      // d near the body, nothing farther out
    parallel(n, [&](int i) { y0[i] = root_y(i); yr[i] = cross_y(s0, i, 0); });
    // The points of line i on the shell at distance dist, with the wing node moved to its place on the real wing.
    // Returns the span position of that node.
    auto raw = [&](const Shell& sh, const Shell& sv, const Vec& w, bool inner, bool at_tip, int i, std::vector<Vec3>& x) {
      const double dist = sh.d, dv = sv.d; x.resize(nj); Vec s(nj);
      for (int j = 0; j < nj; ++j) {
        Vec3 f{0, 0, 0}; for (size_t c = 0; c < w.size(); ++c) f = add(f, keyp[(inner ? 0 : nin) + c][i + size_t(n) * j], w[c]);
        double u, th = std::atan2(f.z, f.y); f = {xm + (1 + dv) * f.x, (1 + dv) * f.y, (1 + dv) * f.z};
        f.z += sv.lift(f.x); sv.foot(f, u);
        x[j] = sh.at(u, th);
        if (j) s[j] = s[j - 1] + norm(sub(x[j], x[j - 1]));
      }
      // On the real wing-body line at the body, on planes y = const at and past the tip.
      double wt = smooth01((dist / d_tip - 0.3) / 0.6), yt = tip + (dist - d_tip);
      if (at_tip) yt = tip;
      else if (inner) yt = (1 - wt) * (cross_y(sh, i, 0) + (y0[i] - yr[i]) * std::exp(-dist * dist / 0.36) + lead(dist) * rate[i]) + wt * yt;
      if (dist == 0) yt = y0[i];
      const double s_tip = inner ? 0 : dist - d_tip;
      Vec3 C = sub(ray(i, yt), x[0]); double L1 = s[nj - 1], reach = std::min(0.7 * L1, 1 + dist);
      for (int j = 0; j < nj; ++j) {
        x[j] = j ? add(x[j], C, 1 - smooth01(s[j] / reach)) : ray(i, yt);
        if (round && s_tip > 0) x[j] = add(x[j], round->turn(i, s_tip, s[j]));
      }
      return yt;
    };
    auto inner_weights = [&](double dist, double& dv) { dv = still(dist) * d_tip / still(d_tip); return weights(nin, dv / d_tip * (nin - 1)); };
    // Next to the wing the body's normal is taken a little to the side: on the wing-body line NASA's fairing patch rounds off and even
    // folds at the wing's thick trailing edge. near_te is 1 there and 0 from 0.06 ahead of it.
    Vec near_te(n); std::vector<Vec3> steady_(n); double dv0; const Vec w00 = inner_weights(0, dv0);
    parallel(n, [&](int i) {
      auto to = [&](int c) { return norm(sub(W(i, y0[i]), W(c, y0[c]))); };
      near_te[i] = root < 0 ? 0 : 1 - smooth01((std::min(to(lc), to(lc + S.base)) - 0.02) / 0.04);
      const Vec3 a = W(i, y0[i]), t = sub(W(i, y0[i] + 1e-4), a); const int up = (i + 1) % n, dn = (i + n - 1) % n;
      Vec3 aside = unit(cross(unit(sub(W(up, y0[up]), W(dn, y0[dn]))), unit(t))); std::vector<Vec3> x; raw(s0, s0, w00, true, false, i, x);
      if (dot(aside, sub(x[1], x[0])) < 0) aside = add({0, 0, 0}, aside, -1);
      const auto q = skin.project(add(a, aside, 0.002 + 0.018 * near_te[i])); steady_[i] = skin.normal(q.u, q.v);
    });
    // One normal for all nodes around the trailing edge, so that they move out side by side.
    Vec3 te{0, 0, 0}; for (int i = lc; i <= lc + S.base; ++i) te = add(te, steady_[i]);
    parallel(n, [&](int i) {
      steady_[i] = unit(add(add({0, 0, 0}, unit(te), near_te[i]), steady_[i], 1 - near_te[i]));
      const Vec3 t = sub(W(i, y0[i] + 1e-4), W(i, y0[i]));
      rate[i] = 1e-4 / std::max(dot(t, steady_[i]), 0.6 * norm(t)) - (cross_y(se, i, 0) - yr[i]) / eps;
    });
    // Restores the first-cell height along line p, whose wing node sits at span yt. Past the tip the cells next to the sheet grow with
    // the distance s from the cap.
    auto respace = [&](std::vector<Vec3>& p, int i, double yt, double s) {
      const Line l(p); const Vec3 t1 = sub(p[1], p[0]);
      auto square = [&](double y, double st) {             // cosine between the line's first piece and the normal of the wing or sheet
        auto at = [&](int c, double yy) { return round && yy > tip ? round->hole(c, yy - tip) : ray(c, yy); };
        Vec3 a = at((i + n - 1) % n, y), b = at((i + 1) % n, y), nw = cross(sub(b, a), sub(at(i, y + st), at(i, y)));
        return std::clamp(std::abs(dot(nw, t1)) / (norm(nw) * norm(t1)), 0.6, 1.0);
      };
      double c = s > 0 ? square(tip, -1e-5) : square(yt, yt - y0[i] < 2e-5 ? 1e-5 : -1e-5);
      if (s > 0) { const double L = round ? round->L[i] : 0.01, w = s * s / (s * s + L * L); c += w * (square(yt, 1e-6 + 0.02 * s) - c); }
      double q = S.h / (c * l.s[1]) - 1; const double L1 = l.s.back();
      double even = s > 0 && round ? RoundTip::kSheetCell * s : 0; even /= 1 + even * S.nj / (0.6 * L1);
      Vec v(l.s);
      for (int j = 1; j < nj; ++j) { v[j] += q * v[j] * std::exp(-v[j] / 0.05); if (even > 0) v[j] = std::hypot(v[j], j * even); }
      std::vector<Vec3> o(p);
      for (int j = 1; j + 1 < nj; ++j) o[j] = l.at(v[j] * L1 / v[nj - 1]);
      p.swap(o);
    };

    // ---- the body surface ----
    std::vector<Vec3> disp(size_t(n) * nj), corr(size_t(n) * nj), extra, r0(size_t(n) * nj);
    // Sliding moves nodes far along their lines. The shells outside follow by a map of the fraction of the line's length, which
    // cannot fold: node j, at fraction before[i][j] on the body, goes to after[i][j] there and on the shells near it.
    // Only what is left is carried outward as a displacement.
    std::vector<Vec> before(n), after(n);
    auto along = [&](int i, double fade, std::vector<Vec3>& x) {
      if (before[i].empty() || fade < 1e-9) return;
      const Vec &a = before[i], &b = after[i]; const std::vector<Vec3> o = x; const Line l(o); const double L = l.s.back();
      for (int j = 1; j + 1 < nj; ++j) {
        const double v = l.s[j] / L, w = smooth01(b[j] / 0.15), shift = w * (b[j] - v) + (1 - w) * (b[j] - a[j]);
        if (shift != 0) x[j] = l.at((v + fade * shift) * L);
      }
    };
    auto id = [&](int i, int j) { return size_t((i + n) % n) + size_t(n) * j; };
    {
      double dv; const Vec w0 = inner_weights(0, dv), w1 = inner_weights(eps, dv); const Shell sv(body, dv);
      std::vector<Vec3> nr(size_t(n) * nj), slope(size_t(n) * nj); Vec len(size_t(n) * nj);
      parallel(n, [&](int i) {
        std::vector<Vec3> x, x1, r(nj), vs(nj); raw(s0, s0, w0, true, false, i, x); if (quick) x1 = x; else raw(se, sv, w1, true, false, i, x1);
        Line l(x); const double reach = 0.4 * std::min(l.s.back(), 1.0); Vec3 span = unit(sub(W(i, y0[i] + 1e-4), W(i, y0[i])));
        // The edge of NASA's fairing patch misses the wing-body line by up to 6e-6 here and there, as much as a first cell, and by up
        // to 9e-5 at the wing's thick trailing edge, where the patch also rounds off and folds. So next to the wing the mesh runs on
        // the plane through the wing-body line and joins the surface at a distance of 0.0003 to 0.002, at the trailing edge
        // 0.002 to 0.012.
        const double join0 = 0.0003 + 0.0017 * near_te[i], join1 = 0.0017 + 0.0083 * near_te[i];
        const Vec3 steady = steady_[i], foot = x[0];
        auto flat = [&](const Vec3& p, const Vec3& v, double s, const Vec3& real) {
          const double w = 1 - smooth01((s - join0) / join1); if (w <= 0) return real;
          return add(add({0, 0, 0}, add(p, v, -dot(sub(p, foot), steady) / dot(v, steady)), w), real, 1 - w);
        };
        for (int j = 0; j < nj; ++j) {
          double u; s0.foot(x[j], u); Vec3 v = s0.normal(u, std::atan2(x[j].z - s0.lift(x[j].x), x[j].y));
          if (j == nj - 1) v.y = 0;
          double q = smooth01(l.s[j] / reach); v = unit(add(add({0, 0, 0}, span, 1 - q), v, q));
          r[j] = j ? cast(x[j], v, steady, 1 - smooth01((l.s[j] - 0.005) / 0.02)) : x[j];
          if (j == nj - 1) r[j].y = 0;
          vs[j] = v;
        }
        for (int j = 1; j < nj; ++j) r[j] = flat(x[j], vs[j], l.s[j], r[j]);
        std::vector<Vec3> c(r); respace(c, i, y0[i], 0);
        const std::vector<Vec3> moved = c;
        for (int j = 1; j + 1 < nj; ++j) if (norm(sub(moved[j], r[j])) > 1e-13) c[j] = skin.project(c[j]).point;
        { const Line g(moved); for (int j = 1; j + 1 < nj; ++j) c[j] = flat(moved[j], steady, g.s[j], c[j]); }
        Line m(c);
        for (int j = 0; j < nj; ++j) {
          auto q = skin.project(c[j]); len[id(i, j)] = m.s[j];
          const double w = 1 - smooth01((m.s[j] - join0) / join1); nr[id(i, j)] = unit(add(add({0, 0, 0}, steady, w), skin.normal(q.u, q.v), 1 - w));
          r0[id(i, j)] = c[j]; disp[id(i, j)] = sub(c[j], x[j]); slope[id(i, j)] = add({0, 0, 0}, sub(x1[j], x[j]), 1 / eps);
        }
      });
      if (T("GLIDE") > 0) {                                // even out the surface mesh away from the wing
        Slide f; f.n = n; f.nj = nj; f.x = r0; f.normal = nr; f.rounds = int(T("GLIDE")); f.even = int(T("EVEN")); f.keep = T("SIZE"); f.across = int(T("ACROSS")); f.fade = T("FADE"); f.again = int(T("AGAIN")); f.free.assign(size_t(n) * nj, 0);
        const auto corner = [&](const Vec3& p) { for (const Vec3& t : tail) if (norm(sub(p, t)) < 1e-9) return true; return false; };
        for (int i = 0; i < n; ++i) for (int j = 1; j < nj; ++j) if (len[id(i, j)] > T("NEAR") && !corner(r0[id(i, j)])) f.free[id(i, j)] = j == nj - 1 ? (tHN > 0 ? 0 : 2) : 1;
        for (int i = 0; i < n; ++i) if (!tail.empty() && std::abs(r0[id(i, nj - 1)].x - tail[0].x) < 1e-6) f.free[id(i, nj - 1)] = 0;   // on the vertical tail edge
        size_t nose = id(0, nj - 1), end = nose; for (int i = 0; i < n; ++i) { if (r0[id(i, nj - 1)].x < r0[nose].x) nose = id(i, nj - 1); if (r0[id(i, nj - 1)].x > r0[end].x) end = id(i, nj - 1); }
        f.free[nose] = f.free[end] = 0;
        const Vec3 p0 = r0[nose], p1 = tail.empty() ? r0[end] : add(tail[0], sub(tail[1], tail[0]), 0.5);
        f.scale = [=, this](const Vec3& p) { if (tHN > 0) return 1.0; const double a = norm(sub(p, p0)) / T("REACH"), b = norm(sub(p, p1)) / T("REACH"); return (1 - (1 - T("FINE")) * std::exp(-a * a)) * (1 - (1 - T("FINET")) * std::exp(-b * b)); };
        if (tHN > 0) {
          auto ends = [=](const Vec3& p) {                 // distances from the nose point and from the tail edge
            double b = norm(sub(p, p1)); if (!tail.empty()) b = std::hypot(p.x - tail[0].x, p.y, std::max({0.0, p.z - std::max(tail[0].z, tail[1].z), std::min(tail[0].z, tail[1].z) - p.z}));
            return std::pair{norm(sub(p, p0)), b};
          };
          const double hr = T("HR"); f.extra = T("HK"); f.order = T("ORDER");
          f.longest = [=](const Vec3& p) { const auto [e, b] = ends(p); return level * std::min(tHJ * tHN + tHS * e, tHJ * tHT + tHS * b); };
          f.near = [=](const Vec3& p) { const auto [e, b] = ends(p); const double q = std::min(e, b) / hr; return std::exp(-q * q); };
        }
        double sum = 0; for (int i = 0; i < n; i += 5) { const int j = nj / 2; sum += dot(cross(sub(r0[id(i + 1, j)], r0[id(i, j)]), sub(r0[id(i, j + 1)], r0[id(i, j)])), nr[id(i, j)]) > 0 ? 1 : -1; } f.sense = sum > 0 ? 1 : -1;
        f.onto = [&](Vec3& p, Vec3& e) { auto q = skin.project(p); p = q.point; e = skin.normal(q.u, q.v); }; f.parallel = [](int c, const std::function<void(int)>& g_) { parallel(c, g_); };
        if (tHN > 0 && T("PRE") > 0) { Slide e = f; e.longest = nullptr; e.even = 40; e.keep = 1; e.rounds = int(T("PRE")); e.run(); f.x = e.x; f.normal = e.normal; }
        for (int again = 0; again < T("TURNS"); ++again) f.run();
        if (tHN > 0 && T("LAST2") > 0) { f.longest = nullptr; f.even = int(T("EVEN2")); f.keep = T("SIZE2"); f.rounds = int(T("LAST2")); f.run(); }
        const std::vector<Vec3> old = r0;
        for (size_t a = 0; a < r0.size(); ++a) if (f.free[a]) { disp[a] = add(disp[a], sub(f.x[a], r0[a]), 1); r0[a] = f.x[a]; nr[a] = f.normal[a]; }
        if (tHN > 0) parallel(n, [&](int i) {
          std::vector<Vec3> p(nj), q(nj); for (int j = 0; j < nj; ++j) { p[j] = old[id(i, j)]; q[j] = r0[id(i, j)]; }
          const Line a(p), b(q); const double L = a.s.back(), r = L / b.s.back(); Vec from(nj), to(nj);
          for (int j = 0; j < nj; ++j) { const double w = smooth01(b.s[j] / (0.6 * b.s.back())); from[j] = a.s[j] / L; to[j] = f.free[id(i, j)] || j == nj - 1 ? b.s[j] * (1 + (r - 1) * w) / L : from[j]; }
          for (int j = 1; j < nj; ++j) if (!(to[j] > to[j - 1])) throw std::runtime_error("sliding put points out of order on line " + std::to_string(i + 1));
          before[i] = from; after[i] = to;
          std::vector<Vec3> x, x1; raw(s0, s0, w0, true, false, i, x); along(i, 1, x); if (quick) x1 = x; else { raw(se, sv, w1, true, false, i, x1); along(i, 1, x1); }
          for (int j = 1; j < nj; ++j) { const size_t k = id(i, j); disp[k] = sub(r0[k], x[j]); slope[k] = add({0, 0, 0}, sub(x1[j], x[j]), 1 / eps); len[k] = b.s[j]; }
        });
      }
      // Directions in which the k lines leave the body: its normals, smoothed, and along the wing next to the wing.
      for (int i = 0; i < n; ++i) { Vec3& e = nr[id(i, nj - 1)]; e.y = 0; e = unit(e); }
      if (!tail.empty()) for (int i = 0; i < n; ++i) if (std::abs(r0[id(i, nj - 1)].x - tail[0].x) < 1e-6) nr[id(i, nj - 1)] = {1, 0, 0};
      const std::vector<Vec3> real = nr;
      auto directions = [&](double share, std::vector<Vec3>& to) {
      nr = real;
      // The sides of the tail meet the symmetry plane at only 17 degrees, so a line straight aft from the tail edge would leave cells
      // that flat. These lines tilt up and down within the plane instead, more towards the ends of the edge.
      auto fan = [&] {
        if (tail.empty()) return;
        for (int i = 0; i < n; ++i) if (std::abs(r0[id(i, nj - 1)].x - tail[0].x) < 1e-6) {
          const double lo = std::min(tail[0].z, tail[1].z), hi = std::max(tail[0].z, tail[1].z), t = 2 * (r0[id(i, nj - 1)].z - lo) / (hi - lo) - 1;
          const double a = (t > -1e-6 ? 1 : -1) * share * (T("FAN") + T("FANEND") * std::abs(t)) * M_PI / 180; nr[id(i, nj - 1)] = {std::cos(a), 0, std::sin(a)};
        }
      };
      fan();
      for (int it = 0; it < 20; ++it) {
        std::vector<Vec3> o = nr;
        for (int j = 1; j < nj; ++j) for (int i = 0; i < n; ++i) {
          Vec3 in = o[id(i, j - 1)], ou = j + 1 < nj ? o[id(i, j + 1)] : Vec3{in.x, -in.y, in.z};
          Vec3 e = add(add(add(add(o[id(i, j)], in, 0.5), ou, 0.5), o[id(i - 1, j)], 0.5), o[id(i + 1, j)], 0.5); if (j == nj - 1) e.y = 0;
          nr[id(i, j)] = unit(e);
        }
        fan();
      }
      for (int i = 0; i < n; ++i) for (int j = 1; j < nj; ++j) {
        size_t a = id(i, j); Vec3 span = unit(slope[id(i, 0)]);
        Vec3 e = unit(add(add({0, 0, 0}, span, 1 - smooth01(len[a] / 0.15)), nr[a], smooth01(len[a] / 0.15))); if (j == nj - 1) e.y = 0;
        to[a] = sub(add({0, 0, 0}, e, 1 / std::max(0.6, dot(e, real[a]))), slope[a]);
      }
      };
      directions(1, corr);
      if (T("FANFAR") >= 0) {                              // corr: the mild fan; extra: what the wide one adds near the body
        extra = corr; directions(T("FANFAR"), corr); for (size_t a = 0; a < extra.size(); ++a) extra[a] = sub(extra[a], corr[a]);
      }
    }

    auto shell = [&](int k) {
      const bool inner = k <= S.kin; double dv = d[k];
      const Vec w = inner ? inner_weights(d[k], dv) : weights(nout, std::log(1 + (d[k] - d_tip) / grow) / tmax * (nout - 1));
      const Shell sh(body, d[k]), sv(body, dv); const double s = inner ? 0 : d[k] - d_tip;
      std::vector<Vec3> x;
      for (int i = 0; i < n; ++i) {
        if (k == 0) { for (int j = 0; j < nj; ++j) A.at(i, j, 0) = r0[id(i, j)]; continue; }
        const double yt = raw(sh, sv, w, inner, k == S.kin, i, x), fade = std::exp(-d[k] * d[k] / 0.36);
        along(i, std::exp(-d[k] * d[k] / T("HF")), x);
        for (int j = 1; j < nj; ++j) x[j] = add(add(x[j], disp[id(i, j)], fade), corr[id(i, j)], lead(d[k]));
        if (!extra.empty()) { const double u = d[k] / T("FANLEN"), l = d[k] * std::exp(-u * u); for (int j = 1; j < nj; ++j) x[j] = add(x[j], extra[id(i, j)], l); }
        if (round) {
          double q = inner ? std::exp(-(tip - yt) / 0.06) * smooth01((yt - y0[i]) / 0.3) : 1 / (1 + s * s / 0.0064);
          if (q > 1e-9) { Line l(x); for (int j = 1; j + 1 < nj; ++j) x[j] = add(x[j], round->lean(i, l.s[j]), q); }
        }
        respace(x, i, yt, s);
        x[nj - 1].y = 0;
        for (int j = 0; j < nj; ++j) A.at(i, j, k) = x[j];
      }
      for (int j = 0; j < nj; ++j) A.at(n, j, k) = A.at(0, j, k);
    };
    if (!only.empty()) {
      for (int k : only) shell(k);
      for (int k : only) for (int i = 0; i <= n; ++i) even_line(nj / 3 + 2, nj, T("LAYER"), [&](int j) -> Vec3& { return A.at(i, j, k); });
      sheets(A);
      return;
    }
    parallel(nk, [&](int k) { if (tip_only ? k >= S.kin : !root_only || k <= S.kin) shell(k); });
    if (!tip_only) for (int turn : {0, 1, 0, 1}) parallel(n, [&](int i) {
      // Shells near the body and near the tip are too thin to be treated one by one: they take the shifts of the first shell there.
      if (turn == 0) for (int again = 0; again < 4; ++again) {
        std::vector<Vec> f(S.kin + 1); std::vector<std::vector<Vec3>> v(nk, std::vector<Vec3>(nj));
        for (int k = 0; k < nk; ++k) {
          for (int j = 0; j < nj; ++j) v[k][j] = A.at(i, j, k);
          if (k > S.kin) continue;
          const Line path(v[k]); f[k] = evened(path.s, nj / 3 + 2, T("LAYER")); for (int j = 1; j < nj; ++j) f[k][j] /= path.s[j];
        }
        for (int k = 0; k < nk; ++k) {
          const Line path(v[k]); const double x = d[k] / T("THIN"), y = (d[k] - d_tip) / T("THIN"), wb = 1 / (1 + x * x * x * x), wt = 1 / (1 + y * y * y * y), own = k > S.kin ? 0 : (1 - wb) * (1 - wt);
          for (int j = 1; j + 1 < nj; ++j) { const double r = 1 + wb * (f[0][j] - 1) + wt * (f[S.kin][j] - 1) + own * ((k > S.kin ? 1 : f[k][j]) - 1); if (r != 1) A.at(i, j, k) = path.at(r * path.s[j]); }
        }
      }
      // The rows next to the wing likewise take the shifts of the row on it.
      else for (int again = 0; again < 4; ++again) {
        Vec f0, s0_(nj); for (int j = 1; j < nj; ++j) s0_[j] = s0_[j - 1] + norm(sub(A.at(i, j, 0), A.at(i, j - 1, 0)));
        for (int j = 0; j < nj; ++j) {
          std::vector<Vec3> v(S.kin + 1); for (int k = 0; k <= S.kin; ++k) v[k] = A.at(i, j, k);
          const Line path(v); Vec f = evened(path.s, S.kin / 3 + 2, T("LAYER")); for (int k = 1; k <= S.kin; ++k) f[k] /= path.s[k];
          if (j == 0) f0 = f;
          const double x = s0_[j] / T("THIN"), w = 1 / (1 + x * x * x * x);
          for (int k = 1; k < S.kin; ++k) { const double r = f[k] + w * (f0[k] - f[k]); if (r != 1) A.at(i, j, k) = path.at(r * path.s[k]); }
        }
      }
      for (int k = 0; k < nk; ++k) for (int j = 0; j < nj; ++j) if (i == 0) A.at(n, j, k) = A.at(0, j, k);
    });

    Block B1(ni, nj, S.kin + 1), B2(ni, nj, S.kout + 1);
    std::copy(A.p.begin(), A.p.begin() + long(B1.p.size()), B1.p.begin());
    std::copy(A.p.begin() + long(A.id(0, 0, S.kin)), A.p.end(), B2.p.begin());
    g.blocks = {std::move(B1), std::move(B2), Block(), Block()};
    if (root_only) return;
    // The lines of the sheet past the tip bound block 3, so the growth limit holds for them too; the rows of block 2 next to it follow.
    if (round) parallel(n, [&](int i) {
      Block& B = g.blocks[1]; std::vector<Vec3> v(S.kout + 1); for (int l = 0; l <= S.kout; ++l) v[l] = B.at(i, 0, l);
      even_line(S.kout / 3 + 3, S.kout + 1, T("LAYERT"), [&](int l) -> Vec3& { return v[l]; }, whole(i));
      for (int l = 1; l < S.kout; ++l) {
        const Vec3 go = sub(v[l], B.at(i, 0, l)), o = B.at(i, 0, l); if (norm(go) == 0) continue;
        for (int j = 0; j < nj; ++j) { const double r = norm(sub(B.at(i, j, l), o)) / out[l]; B.at(i, j, l) = j ? add(B.at(i, j, l), go, 1 / (1 + r * r)) : v[l]; }
      }
    });
    if (round) for (int l = 0; l <= S.kout; ++l) for (int j = 0; j < nj; ++j) g.blocks[1].at(n, j, l) = g.blocks[1].at(0, j, l);
    cap(out);
    if (round) mend(out);
    patches();
  }

  // Developer report on single shells: angles between the i and j lines, and a dump for plotting.
  void sheets(const Block& A) {
    std::ofstream f("sheets.txt"); f.precision(12); f << ni << ' ' << nj << ' ' << only.size() << '\n';
    // Step 1 is the mesh itself, step 2 the thinned one.
    for (int k : only) for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) { const Vec3& p = A.at(i, j, k); f << p.x << ' ' << p.y << ' ' << p.z << '\n'; }
    for (int st : {1, 2}) for (int k : only) {
      Worst w; int bad = 0;
      for (int j = 0; j + st < nj; j += st) for (int i = 0; i + st < ni; i += st) {
        const Vec3 c[4] = {A.at(i, j, k), A.at(i + st, j, k), A.at(i + st, j + st, k), A.at(i, j + st, k)}; double lo = 180;
        for (int q = 0; q < 4; ++q) {
          Vec3 u = sub(c[(q + 1) % 4], c[q]), v = sub(c[(q + 3) % 4], c[q]);
          double a = std::atan2(norm(cross(u, v)), dot(u, v)) * 180 / M_PI; lo = std::min({lo, a, 180 - a});
          if (k == 0 && j) {                               // and between the edges and the body normal: long cells across the tail tip
            auto e = plane.fuselage().project(c[q]); Vec3 m = plane.fuselage().normal(e.u, e.v);
            for (const Vec3& t : {u, v}) { double x = std::acos(std::clamp(dot(m, t) / (norm(m) * norm(t)), -1.0, 1.0)) * 180 / M_PI; lo = std::min({lo, x, 180 - x}); }
          }
        }
        if (lo < 20) ++bad;
        if (lo < w.v) w = {lo, 0, i, j, k, c[0]};
      }
      double gj = 1, gs = 1;                               // cell growth along the lines, and between neighbours on the symmetry line
      auto len = [&](int i, int j, int i2, int j2) { return norm(sub(A.at(i % (ni - 1), j, k), A.at(i2 % (ni - 1), j2, k))); };
      auto ratio = [](double a, double b) { return std::max(a / b, b / a); };
      for (int i = 0; i + 1 < ni; i += st) {
        for (int j = st; j + st < nj; j += st) gj = std::max(gj, ratio(len(i, j - st, i, j), len(i, j, i, j + st)));
        gs = std::max(gs, ratio(len(i, nj - 1, i + st, nj - 1), len(i + st, nj - 1, i + 2 * st, nj - 1)));
      }
      std::printf("shell %d step %d: distance %.4g, smallest angle %.2f at (%d,%d) xyz %.4g %.4g %.4g, %d cells under 20, growth %.2f along lines, %.2f on the symmetry line\n", k + 1, st, d[k], w.v, w.i + 1, w.j + 1, w.p.x, w.p.y, w.p.z, bad, gj, gs);
    }
  }

  // ---- tip blocks ----
  // One plane pattern fills the hole of every shell: a ring of depth nr along the edge and a rectangular block inside it.
  struct Pattern { std::vector<Vec3> ring, inner; };
  // Fractions of the way from the edge (0) to the middle (1) of a column of half length H; e: first cell.
  Vec depth(double H, double e) const {
    const int nr = S.ring; Vec r = geometric(std::min(e / (0.4 * H), 0.9 / nr), 1, nr), f(nr + S.half + 1);
    for (int q = 0; q <= nr; ++q) f[q] = 0.4 * r[q];
    const double last = 0.48 / S.half; Vec in = vinokur(std::min(0.4 * (1 - r[nr - 1]), last), last, 0.6, S.half);
    for (int q = 1; q <= S.half; ++q) f[nr + q] = 0.4 + in[q];
    f[nr + S.half] = 1; return f;
  }
  static double bow(double t) { return t < 0.4 ? t / 0.4 : 1 - 0.8 * std::sin(M_PI / 2 * (t - 0.4) / 0.6); }
  // How far column c bends toward the middle of the section at depth t, in x.
  static double bend_x(double t, double x, double x0, double x1, double t0, double t1) {
    return 0.23 * bow(t) * (t1 * std::exp(-std::pow((x - x1) / (3 * t1), 2)) - t0 * std::exp(-std::pow((x - x0) / (3 * t0), 2)));
  }
  Pattern pattern(const std::vector<Vec3>& E, double first) const {
    const int nr = S.ring, m = 2 * S.half, a = nr + S.half, n = ni - 1, nx = half - m;
    auto mix = [](Vec3 p, Vec3 q, double t) { return add(p, sub(q, p), t); };
    auto up = [&](int c) { return E[m + c]; }; auto low = [&](int c) { return E[(n - c) % n]; };
    std::vector<Vec> f; for (int c = 0; c <= nx; ++c) f.push_back(depth(0.5 * norm(sub(up(c), low(c))), first));
    const double x0 = up(0).x, x1 = up(nx).x, t0 = 0.5 * norm(sub(up(0), low(0))), t1 = 0.5 * norm(sub(up(nx), low(nx)));
    // Column c from the upper (q = 0) to the lower edge (q = 2a). At both ends it leans inward through the ring, then bulges out.
    auto column = [&](int c, int q) {
      bool u = q <= a; double t = f[c][u ? q : 2 * a - q]; Vec3 e = u ? up(c) : low(c), o = u ? low(c) : up(c), p = mix(e, mix(e, o, 0.5), t);
      p.x += bend_x(t, e.x, x0, x1, t0, t1); return p;
    };
    Pattern P; P.ring.resize(size_t(n + 1) * (nr + 1)); P.inner.resize(size_t(nx + 1) * (m + 1));
    for (int i = 0; i <= n; ++i) {
      const bool side_up = i >= m && i <= m + nx, side_low = i >= 2 * m + nx || i == 0;
      if (side_up || side_low) { for (int q = 0; q <= nr; ++q) P.ring[i + size_t(n + 1) * q] = side_up ? column(i - m, q) : column(i ? n - i : 0, 2 * a - q); continue; }
      Vec3 e = E[i], o = i < m ? column(0, nr + m - i) : column(nx, nr + i - m - nx); double w = norm(sub(o, e));
      Vec r = geometric(std::min(first / w, 0.9 / nr), 1, nr);
      for (int q = 0; q <= nr; ++q) P.ring[i + size_t(n + 1) * q] = q == 0 ? e : q == nr ? o : mix(e, o, r[q]);
    }
    for (int q = 0; q <= m; ++q) for (int c = 0; c <= nx; ++c) P.inner[c + size_t(nx + 1) * q] = column(c, nr + q);
    return P;
  }

  // A point of the cap with what the lines leaving it need: place, direction, depth t (0 rim, 1 middle) and turning radius.
  struct Foot { Vec3 c, D; double t, L; int rim; };

  // The same pattern laid over the round cap. Places on the cap are (u, phi): u as on the wing, phi the fraction of the arc across,
  // from the upper (0) to the lower rim (1).
  void wall_pattern(std::vector<Foot>& ring, std::vector<Foot>& inner) const {
    const RoundTip& R = *round; const Surface3& cap = R.cap;
    const int nr = S.ring, m = 2 * S.half, a = nr + S.half, n = ni - 1, nx = half - m; const double first = 1.2 * S.h;
    // Tables: arc along the rim from the nose, and cap parameter v for phi.
    const int NU = 4000, KU = 300, KP = 64;
    Vec ell(NU + 1); for (int k = 1; k <= NU; ++k) { double p = double(k - 1) / NU, q = double(k) / NU; ell[k] = ell[k - 1] + 0.5 * (norm(sub(cap.point(q, 0), cap.point(p, 0))) + norm(sub(cap.point(q, 1), cap.point(p, 1)))); }
    auto l_of = [&](double u) { double x = std::clamp(u, 0.0, 1.0) * NU; int k = std::min(int(x), NU - 1); return ell[k] + (x - k) * (ell[k + 1] - ell[k]); };
    auto u_of = [&](double l) { if (l <= 0) return 0.0; if (l >= ell[NU]) return 1.0; int k = int(std::upper_bound(ell.begin(), ell.end(), l) - ell.begin()) - 1; return (k + (l - ell[k]) / (ell[k + 1] - ell[k])) / NU; };
    std::vector<double> vt(size_t(KU + 1) * (KP + 1)); Vec width(KU + 1);
    parallel(KU + 1, [&](int k) {
      const double u = double(k) * k / (double(KU) * KU); const int M = 400; Vec s(M + 1); Vec3 p = cap.point(u, 1);
      for (int q = 1; q <= M; ++q) { Vec3 r = cap.point(u, 1 - double(q) / M); s[q] = s[q - 1] + norm(sub(r, p)); p = r; }
      width[k] = s[M];
      for (int c = 0, q = 0; c <= KP; ++c) { double t = s[M] * c / KP; while (q + 2 <= M && s[q + 1] < t) ++q; vt[k + size_t(KU + 1) * c] = 1 - (q + std::clamp((t - s[q]) / (s[q + 1] - s[q]), 0.0, 1.0)) / M; }
    });
    auto row = [&](double u, int& k) { double x = std::sqrt(std::clamp(u, 0.0, 1.0)) * KU; k = std::min(int(x), KU - 1); return x - k; };
    auto wide = [&](double u) { int k; double f = row(u, k); return width[k] + f * (width[k + 1] - width[k]); };
    auto v_of = [&](double u, double phi) {
      int k; double f = row(u, k), y = std::clamp(phi, 0.0, 1.0) * KP; int c = std::min(int(y), KP - 1); y -= c;
      auto at = [&](int kk, int cc) { return vt[kk + size_t(KU + 1) * cc]; };
      return (1 - f) * ((1 - y) * at(k, c) + y * at(k, c + 1)) + f * ((1 - y) * at(k + 1, c) + y * at(k + 1, c + 1));
    };
    // ahead: distance from the trailing edge along the rim; negative values lie on the flat end face behind it.
    const double total = ell[NU]; const Vec3 cu = wing.section(tip, 1), cl = wing.section(tip, -1), nface = R.nml[S.half];
    auto face_len = [&](double phi) { return norm(sub(cap.point(1, v_of(1, phi)), add(cu, sub(cl, cu), phi))); };
    auto place = [&](double ahead, double phi) {
      if (ahead >= 0) { double u = u_of(total - ahead); return cap.point(u, v_of(u, phi)); }
      Vec3 lo = add(cu, sub(cl, cu), phi), hi = cap.point(1, v_of(1, phi)); double w = norm(sub(hi, lo));
      return add(hi, sub(lo, hi), std::min(1.0, -ahead / std::max(w, 1e-12)));
    };
    auto facing = [&](double ahead, double phi, double dphi) {     // wall normal averaged over neighbouring cells
      const double u = u_of(total - std::max(ahead, 0.0)), w = 8e-4, f = smooth01(0.5 + 0.5 * ahead / w); Vec3 s{0, 0, 0};
      for (int k = -3; k <= 3; ++k) s = add(s, cap.normal(std::max(u, 1e-6), v_of(u, phi + k * dphi / 3)), 4 - std::abs(k));
      return unit(add(add({0, 0, 0}, unit(s), f), nface, 1 - f));
    };
    // Nose: with c the length of the line to which the cap folds at u = 0, (u, phi) are taken as confocal half ellipses in a plane.
    const double fold = norm(sub(cap.point(0, 0.5), cap.point(0, 1)));
    auto ellipse_arc = [&](double r, double th) {                  // length of the half ellipse from the upper end to th
      const double A = std::sqrt(r * r + fold * fold); double s = 0; const int M = 48;
      for (int k = 0; k < M; ++k) { double x = th * (k + 0.5) / M; s += std::hypot(A * std::cos(x), r * std::sin(x)); }
      return s * th / M;
    };
    auto to_plane = [&](double u, double phi) {
      const double r = l_of(u), all = 2 * ellipse_arc(r, M_PI / 2); double lo = 0, hi = M_PI;
      for (int it = 0; it < 50; ++it) { double x = 0.5 * (lo + hi), s = x <= M_PI / 2 ? ellipse_arc(r, x) : all - ellipse_arc(r, M_PI - x); (s < phi * all ? lo : hi) = x; }
      double th = 0.5 * (lo + hi); return Vec3{std::sqrt(r * r + fold * fold) * std::sin(th), 0, r * std::cos(th)};
    };
    auto from_plane = [&](const Vec3& p, double& u, double& phi) {
      const double A2 = p.x * p.x, B2 = p.z * p.z, c2 = fold * fold, k = c2 - A2 - B2, rho = std::max(0.0, 0.5 * (-k + std::sqrt(k * k + 4 * B2 * c2))), r = std::sqrt(rho);
      double sn = std::min(1.0, p.x / std::sqrt(rho + c2)), th = std::asin(sn); const double all = 2 * ellipse_arc(r, M_PI / 2), s = ellipse_arc(r, th);
      phi = (p.z >= 0 ? s : all - s) / all; u = u_of(r);
    };

    Vec prm(n); for (int i = 0; i < n; ++i) prm[i] = std::abs(param(i, tip));
    auto xs = [&](int i) { return R.e[(i + n) % n].x; };
    auto half_wide = [&](int c) { return 0.5 * norm(sub(R.e[m + c], R.e[(n - c) % n])); };
    const double x0 = xs(m), x1 = xs(m + nx), t0 = half_wide(0), t1 = half_wide(nx);
    struct Place { double ahead, phi, t; };
    std::vector<Vec> f; for (int c = 0; c <= nx; ++c) f.push_back(depth(0.5 * wide(prm[m + c]), first));
    auto column = [&](int c, int q) {
      const bool u = q <= a; const double t = f[c][u ? q : 2 * a - q], phi = u ? 0.5 * t : 1 - 0.5 * t, w = smooth01(phi);
      const double l = (1 - w) * l_of(prm[m + c]) + w * l_of(prm[(n - c) % n]), x = u ? xs(m + c) : xs(n - c);
      return Place{total - l - bend_x(t, x, x0, x1, t0, t1), phi, t};
    };
    auto radius = [&](int i) { const int c = (i + n) % n; return R.L[c] * std::pow(R.far[c] / R.L[c], 1.6); };
    auto foot = [&](const Place& p, int rim, double Lr, double cell) {
      Foot o; o.t = p.t; o.rim = (rim + n) % n; o.L = Lr;
      const double up = p.phi; o.c = place(p.ahead, up);
      Vec3 q = facing(p.ahead, up, cell), b = add({0, 1, 0}, q, -q.y); const double bl = norm(b);
      if (bl > 1e-6) q = add(q, b, RoundTip::tan30 * (1 - p.t) * (1 - p.t) / std::max(bl, 0.2));
      o.D = q; return o;
    };
    auto cell = [&](int c, int q) { return 0.5 * std::abs(column(c, std::min(q + 1, 2 * a)).phi - column(c, std::max(q - 1, 0)).phi); };
    auto col_foot = [&](int c, int q) { Place p = column(c, q); return foot(p, q <= a ? m + c : n - c, 0.5 * (radius(m + c) + radius(n - c)) + (1 - p.t) * 0.5 * (q <= a ? 1 : -1) * (radius(m + c) - radius(n - c)), std::max(cell(c, q), 0.01)); };
    ring.assign(size_t(n + 1) * (nr + 1), {}); inner.assign(size_t(nx + 1) * (m + 1), {});
    struct Laid { Place p; int rim = 0; double L = 0, cell = 0.02; }; std::vector<Laid> laid(ring.size()), core(inner.size());
    parallel(n + 1, [&](int i) {
      auto put = [&](int q, const Foot& x) { ring[i + size_t(n + 1) * q] = x; };
      const bool side_up = i >= m && i <= m + nx, side_low = i >= 2 * m + nx || i == 0;
      if (side_up || side_low) for (int q = 0; q <= nr; ++q) { const int cc = side_up ? i - m : i ? n - i : 0, cq = side_up ? q : 2 * a - q; put(q, col_foot(cc, cq)); laid[i + size_t(n + 1) * q].p = column(cc, cq); }
      else {
        const bool back = i < m; const int cc = back ? 0 : nx, cq = back ? nr + m - i : nr + i - m - nx; const Place o = column(cc, cq); const Foot fo = col_foot(cc, cq);
        std::function<Place(double)> way;                 // path from the rim node to the point o on the end column
        if (back) {
          const bool flat = i >= lc && i <= lc + S.base; const double p0 = i <= lc ? 1 : i >= lc + S.base ? 0 : double(lc + S.base - i) / S.base, a0 = flat ? 0 : total - l_of(prm[i]);
          way = [=](double x) { double phi = p0 + (o.phi - p0) * x; return Place{(1 - x) * (flat ? -face_len(phi) : a0) + x * o.ahead, phi, x * o.t}; };
        } else {
          const double r = l_of(prm[i]); const Vec3 p0{0, 0, i <= half + S.half ? r : -r}, p1 = to_plane(u_of(total - o.ahead), o.phi);
          way = [=](double x) { double u, phi; from_plane(add(p0, sub(p1, p0), x), u, phi); return Place{total - l_of(u), phi, x * o.t}; };
        }
        const int M = 400; Vec s(M + 1); Vec3 last = R.e[i];
        for (int k = 1; k <= M; ++k) { Place p = way(double(k) / M); Vec3 c = place(p.ahead, p.phi); s[k] = s[k - 1] + norm(sub(c, last)); last = c; }
        Vec r = geometric(std::min(first / s[M], 0.9 / nr), 1, nr);
        for (int q = 0, k = 0; q <= nr; ++q) {
          const double v = r[q] * s[M]; while (k + 2 <= M && s[k + 1] < v) ++k;
          const double x = q == 0 ? 0 : (k + std::clamp((v - s[k]) / (s[k + 1] - s[k]), 0.0, 1.0)) / M;
          if (q < nr) { const Place w = way(x); laid[i + size_t(n + 1) * q] = {w, i, radius(i) + x * (fo.L - radius(i)), 0.02}; put(q, foot(w, i, radius(i) + x * (fo.L - radius(i)), 0.02)); }
          else { laid[i + size_t(n + 1) * q].p = o; put(q, fo); }
        }
      }
      ring[i].c = R.e[i % n];
    });
    for (int q = 0; q <= m; ++q) for (int c = 0; c <= nx; ++c) { inner[c + size_t(nx + 1) * q] = col_foot(c, nr + q); core[c + size_t(nx + 1) * q].p = column(c, nr + q); }

    // Behind the blade-like end of the cap the pattern crosses the edges of the end face. There its nodes slide along the
    // surface to open the angles between the lines, with little change of the spacing.
    const int cm = std::min(8, nx / 3), ir = std::min(8, nx / 3);                       // reach along the chord
    struct Ref { Foot* f; Place* p; }; std::vector<std::vector<Ref>> node; std::vector<Vec3> X; std::vector<char> hold; std::map<std::pair<int, int>, int> rid, cid;
    auto r_node = [&](int i, int q) {                      // i counts from -ir to m + ir
      const int w = (i + n) % n; auto [it, fresh] = rid.try_emplace({i, q}, int(node.size()));
      if (fresh) { node.push_back({{&ring[w + size_t(n + 1) * q], &laid[w + size_t(n + 1) * q].p}}); if (w == 0) node.back().push_back({&ring[n + size_t(n + 1) * q], &laid[n + size_t(n + 1) * q].p}); X.push_back(node.back()[0].f->c); hold.push_back(q <= 1 || i == -ir || i == m + ir); }
      return it->second;
    };
    auto c_node = [&](int c, int q) {
      const int on = c == 0 ? r_node(m - q, nr) : q == 0 ? r_node(m + c, nr) : q == m ? r_node(-c, nr) : -1;
      auto [it, fresh] = cid.try_emplace({c, q}, on);
      if (fresh) { Ref r{&inner[c + size_t(nx + 1) * q], &core[c + size_t(nx + 1) * q].p}; if (on >= 0) node[on].push_back(r); else { it->second = int(node.size()); node.push_back({r}); X.push_back(r.f->c); hold.push_back(c == cm); } }
      return it->second;
    };
    std::vector<std::array<int, 4>> quads;
    for (int q = 0; q < nr; ++q) for (int i = -ir; i < m + ir; ++i) quads.push_back({r_node(i, q), r_node(i + 1, q), r_node(i + 1, q + 1), r_node(i, q + 1)});
    for (int q = 0; q < m; ++q) for (int c = 0; c < cm; ++c) quads.push_back({c_node(c, q), c_node(c, q + 1), c_node(c + 1, q + 1), c_node(c + 1, q)});
    std::vector<std::vector<std::pair<int, int>>> of(node.size()); std::vector<std::array<double, 4>> len(quads.size());
    std::vector<Vec3> face(node.size()); for (size_t a = 0; a < node.size(); ++a) face[a] = facing(node[a][0].p->ahead, node[a][0].p->phi, 0.03);
    double delta = 0.3; Vec count(quads.size(), 1.0);
    auto cost = [&](int a, const Vec3& x, const Vec3& normal) {
      double t = 0;
      for (auto [c, k] : of[a]) {
        const auto& v = quads[c]; Vec3 y[4]; for (int r = 0; r < 4; ++r) y[r] = r == k ? x : X[v[r]];
        for (int r = 0; r < 4; ++r) {
          const Vec3 e = sub(y[(r + 1) & 3], y[r]), f = sub(y[(r + 3) & 3], y[r]);
          const double J = dot(cross(e, f), r == k ? normal : face[v[r]]) / (norm(e) * norm(f) + 1e-300), h = 0.5 * (J + std::sqrt(J * J + delta * delta)); t += count[c] / (h * h);
        }
        for (int r : {k, (k + 3) & 3}) { const double z = std::log((norm(sub(y[(r + 1) & 3], y[r])) + 1e-300) / len[c][r]); t += 0.5 * z * z; }
      }
      return t;
    };
    // The nodes run around the section in opposite senses in ring and core; both are listed so that J has one sign.
    for (int part : {0, 1}) {
      const size_t from = part ? size_t(nr) * (m + 2 * ir) : 0, to = part ? quads.size() : size_t(nr) * (m + 2 * ir); double sum = 0;
      for (size_t c = from; c < to; ++c) { const auto& v = quads[c]; sum += dot(cross(sub(X[v[1]], X[v[0]]), sub(X[v[3]], X[v[0]])), face[v[0]]) > 0 ? 1 : -1; }
      if (sum < 0) for (size_t c = from; c < to; ++c) std::swap(quads[c][1], quads[c][3]);
    }
    of.assign(node.size(), {}); for (int c = 0; c < int(quads.size()); ++c) for (int k = 0; k < 4; ++k) { of[quads[c][k]].push_back({c, k}); len[c][k] = norm(sub(X[quads[c][(k + 1) & 3]], X[quads[c][k]])); }
    const int rounds = 100;
    for (int it = 0; it < rounds; ++it) {
      delta = it < rounds / 2 ? 0.3 : 0.05;
      for (int a = 0; a < int(node.size()); ++a) if (!hold[a]) {
        Place& p = *node[a][0].p; double c0 = cost(a, X[a], face[a]); double size = 1e9; for (auto [c, k] : of[a]) size = std::min({size, len[c][k], len[c][(k + 3) & 3]});
        const double w = std::max(1e-9, norm(sub(place(p.ahead, std::min(1.0, p.phi + 0.01)), place(p.ahead, std::max(0.0, p.phi - 0.01)))) / (std::min(1.0, p.phi + 0.01) - std::max(0.0, p.phi - 0.01)));
        for (double st : {0.4, 0.1, 0.02}) {               // pattern search along and across
          bool moved = false;
          for (auto [da, dp] : {std::pair{1., 0.}, {-1., 0.}, {0., 1.}, {0., -1.}, {.7, .7}, {-.7, .7}, {.7, -.7}, {-.7, -.7}}) {
            Place q = p; q.ahead += da * st * size; q.phi = std::clamp(q.phi + dp * st * size / w, 0.0, 1.0); const Vec3 y = place(q.ahead, q.phi); const Vec3 N = facing(q.ahead, q.phi, 0.03); const double c = cost(a, y, N);
            if (c < c0 - 1e-9) { c0 = c; p = q; X[a] = y; face[a] = N; moved = true; }
          }
          if (moved) break;
        }
      }
      if (it % 5 == 4) for (size_t c = 0; c < quads.size(); ++c) {        // poor cells count more
        const auto& v = quads[c]; double low = 1;
        for (int r = 0; r < 4; ++r) { const Vec3 e = sub(X[v[(r + 1) & 3]], X[v[r]]), f = sub(X[v[(r + 3) & 3]], X[v[r]]); low = std::min(low, dot(cross(e, f), face[v[r]]) / (norm(e) * norm(f) + 1e-300)); }
        if (low < 0.45) count[c] = std::min(1e3, 1.25 * count[c]);
      }
    }
    for (size_t a = 0; a < node.size(); ++a) if (!hold[a]) for (const Ref& r : node[a]) {
      const Place q = *node[a][0].p; const Foot old = *r.f; *r.p = q; Foot fresh = foot({q.ahead, q.phi, old.t}, old.rim, old.L, 0.03); fresh.rim = old.rim; *r.f = fresh;
    }
  }

  struct Frame {
    Vec3 t, b, c;
    Frame() = default;
    Frame(const Vec3& along_, const Vec3& away) { t = unit(along_); b = unit(add(away, t, -dot(away, t))); c = cross(t, b); }
  };
  void cap(const Vec& out) {
    const Block& B = g.blocks[1]; const int nr = S.ring, m = 2 * S.half, n = ni - 1, nx = half - m, nJ = S.kout + 1;
    Block &R3 = g.blocks[2], &R4 = g.blocks[3]; R3 = Block(n + 1, nJ, nr + 1); R4 = Block(nx + 1, nJ, m + 1);
    std::vector<Foot> f3, f4; if (round) wall_pattern(f3, f4);
    std::vector<Frame> frame0(n);
    // Around the blade-like back end of the cap the directions of the lines are averaged over a distance that grows with s.
    struct Spot { int b, i, q; Vec3 c, D; double area; }; std::vector<Spot> spots; std::map<std::array<int, 3>, int> spot_of;
    if (round) {
      const int wide = std::min(20, nx / 2);
      auto put = [&](int b, int i, int q, const std::vector<Foot>& ft, int ni_, int nq) {
        auto C = [&](int a, int e) { if (b == 0) a = (a + n) % n; else a = std::clamp(a, 0, ni_ - 1); return ft[a + size_t(ni_) * std::clamp(e, 0, nq - 1)].c; };
        spot_of[{b, i, q}] = int(spots.size()); spots.push_back({b, i, q, ft[i + size_t(ni_) * q].c, ft[i + size_t(ni_) * q].D, 0.25 * norm(cross(sub(C(i + 1, q), C(i - 1, q)), sub(C(i, q + 1), C(i, q - 1))))});
      };
      for (int q = 0; q <= nr; ++q) for (int i = -wide; i <= m + wide; ++i) put(0, (i + n) % n, q, f3, n + 1, nr + 1);
      for (int q = 1; q < m; ++q) for (int c = 1; c <= wide; ++c) put(1, c, q, f4, nx + 1, m + 1);
    }
    if (round) for (int i = 0; i < n; ++i) frame0[i] = Frame(sub(round->e[(i + 1) % n], round->e[(i + n - 1) % n]), sub(f3[i + size_t(n + 1)].c, round->e[i]));
    parallel(nJ, [&](int l) {
      std::vector<Vec3> E(n); for (int i = 0; i < n; ++i) E[i] = B.at(i, 0, l);
      const double s = out[l]; Pattern P = pattern(round ? E : [&] { std::vector<Vec3> t(n); for (int i = 0; i < n; ++i) t[i] = B.at(i, 0, 0); return t; }(), 1.2 * S.h + (round ? RoundTip::kRimCell * s : 0));
      // Frame of the sheet at each node: along it, in the direction of the rows leaving it (60 degrees from the sheet at the wall,
      // square farther out), and across. The wall near the rim is carried along in it.
      std::vector<Frame> frame(n);
      if (round && l) for (int i = 0; i < n; ++i) {
        const Vec3 t = sub(E[(i + 1) % n], E[(i + n - 1) % n]), go = unit(sub(E[i], B.at(i, 0, l - 1)));
        Vec3 N = unit(cross(t, go)); if (dot(N, sub(E[i], B.at(i, 1, l))) < 0) N = add({0, 0, 0}, N, -1);
        frame[i] = Frame(t, add(N, go, 0.577 / (1 + s * s / (round->L[i] * round->L[i]))));
      }
      std::vector<Vec3> mean(spots.size()); const double width = std::min(0.7 * s, 4e-3);
      if (l) for (size_t a = 0; a < spots.size(); ++a) {
        Vec3 v = add({0, 0, 0}, spots[a].D, spots[a].area);
        for (size_t c = 0; c < spots.size(); ++c) if (c != a) { const Vec3 r = sub(spots[c].c, spots[a].c); const double x = dot(r, r) / (width * width); if (x < 12) v = add(v, spots[c].D, spots[c].area * std::exp(-x)); }
        const double from = spots[a].b == 0 ? std::min(spots[a].i, n - spots[a].i) - (spots[a].i <= m + 20 ? m : 0) : spots[a].i, fade = 1 - smooth01((from - 8) / 12.0);
        mean[a] = add(spots[a].D, sub(add({0, 0, 0}, unit(v), norm(spots[a].D)), spots[a].D), fade);
      }
      auto set = [&](Block& K, int i, int q, const Vec3& e, const std::vector<Foot>& ft) {
        if (!round) { K.at(i, l, q) = {e.x, B.at(0, 0, l).y, e.z}; return; }
        const Foot& x = ft[i + size_t(K.ni) * q];
        if (l == 0) { K.at(i, l, q) = x.c; return; }
        const RoundTip& R = *round; const double w = s * s / (s * s + x.L * x.L), z = (1 - x.t) * (1 - x.t);
        // Rows closer to the sheet than about s keep their distance from it, in its own frame; farther in they go their own way.
        const double rho = norm(sub(x.c, R.e[x.rim])), r = rho / s, zn = 1 / (1 + r * r);
        const auto sp = spot_of.find({K.ni == n + 1 ? 0 : 1, K.ni == n + 1 ? i % n : i, q}); const Vec3 go = sp == spot_of.end() ? x.D : mean[sp->second];
        Vec3 near = add(add({0, 0, 0}, add(x.c, go, s), 1 - zn), [&] {
          const Vec3 v = sub(x.c, R.e[x.rim]); const Frame &a = frame0[x.rim], &b = frame[x.rim];
          return add(add(add(E[x.rim], b.t, dot(v, a.t)), b.b, dot(v, a.b)), b.c, dot(v, a.c));
        }(), zn);
        Vec3 far_{e.x, tip + s + (x.c.y - tip) / (1 + s * s / 0.09) + z * (E[x.rim].y - tip - s), e.z};
        K.at(i, l, q) = add(near, sub(far_, near), w);
      };
      for (int q = 0; q <= nr; ++q) for (int i = 0; i <= n; ++i) set(R3, i, q, P.ring[i + size_t(n + 1) * q], f3);
      for (int q = 0; q <= m; ++q) for (int i = 0; i <= nx; ++i) set(R4, i, q, P.inner[i + size_t(nx + 1) * q], f4);
      // Shared points are copied, so that the joins are bit-identical.
      for (int i = 0; i <= n; ++i) R3.at(i, l, 0) = B.at(i, 0, l);
      for (int q = 0; q <= nr; ++q) R3.at(n, l, q) = R3.at(0, l, q);
      for (int c = 0; c <= nx; ++c) { R4.at(c, l, 0) = R3.at(m + c, l, nr); R4.at(c, l, m) = R3.at(n - c, l, nr); }
      for (int q = 0; q <= m; ++q) { R4.at(0, l, q) = R3.at(m - q, l, nr); R4.at(nx, l, q) = R3.at(m + nx + q, l, nr); }
    });
  }

  // Points on the joins of blocks 3 and 4 are copied from block 3, so that they are bit-identical.
  void share() {
    const int n = ni - 1, nr = S.ring, m = 2 * S.half, nx = half - m; Block &R3 = g.blocks[2], &R4 = g.blocks[3];
    for (int l = 0; l <= S.kout; ++l) {
      for (int q = 0; q <= nr; ++q) R3.at(n, l, q) = R3.at(0, l, q);
      for (int c = 0; c <= nx; ++c) { R4.at(c, l, 0) = R3.at(m + c, l, nr); R4.at(c, l, m) = R3.at(n - c, l, nr); }
      for (int q = 0; q <= m; ++q) { R4.at(0, l, q) = R3.at(m - q, l, nr); R4.at(nx, l, q) = R3.at(m + nx + q, l, nr); }
    }
  }

  // At the tip the growth limit holds through the whole boundary layer except behind the trailing edge, where the repaired cells
  // leave no room for it beyond the layers of the gate. 1: whole layer, for node i around the ring.
  double whole(int i) const { const int m = 2 * S.half; const double from = i <= half ? i - m : 2 * half - i; return smooth01((from - T("ZONE") * S.half / 5) / 8); }

  // Moves the nodes of a line leaving a wall along it, just enough to keep the growth below the limit in its first cells: at least
  // the given number, and as far as the boundary layer may reach.
  static void even_line(int near, int count, double reach, const std::function<Vec3&(int)>& at, double w = 1) {
    for (int round_ = 0; round_ < 8; ++round_) {
      std::vector<Vec3> v(count); for (int l = 0; l < count; ++l) v[l] = at(l);
      const Line path(v); Vec t = evened(path.s, near, reach); bool any = false;
      if (w < 1) { const Vec q = evened(path.s, near, 0); for (int l = 0; l < count; ++l) t[l] = q[l] + w * (t[l] - q[l]); }
      for (int l = 1; l + 1 < count; ++l) if (t[l] != path.s[l]) { at(l) = path.at(t[l]); any = true; }
      if (!any) return;
    }
  }
  static Vec evened(const Vec& s, int near, double reach) {
    const int count = int(s.size()); const double lim = std::exp(0.1685);
    near = std::max(near, int(std::lower_bound(s.begin(), s.end(), reach) - s.begin()) + 1); near = std::min(near, count - 8);
    Vec t(s); const int top = near + 6;
    for (int it = 0; it < 4000; ++it) {
      bool hit = false;
      for (int l = 1; l < near; ++l) {
        const double a = t[l] - t[l - 1], b = t[l + 1] - t[l], both = a + b;
        if (l + 1 > top) break;
        if (b > lim * a * 1.0005) { t[l] = t[l - 1] + both / (1 + lim); hit = true; } else if (a > lim * b * 1.0005) { t[l] = t[l - 1] + both * lim / (1 + lim); hit = true; }
      }
      if (!hit) break;
    }
    return t;
  }

  // The last bad cells, behind the thin upright end of the tip cap at the trailing edge. The layers are too thin to be moved one
  // by one, so the repair works on every third layer or so, and splines in log s carry it to the layers between.
  void mend(const Vec& out) {
    const int n = ni - 1, nr = S.ring, m = 2 * S.half, nx = half - m, nJ = S.kout + 1;
    std::vector<int> key{0}; for (int l = 1; l < nJ; ++l) if (out[l] > 6e-5 && (key.size() == 1 || out[l] > 1.35 * out[key.back()] || l == nJ - 1)) key.push_back(l);
    const int nk = int(key.size()); Grid h; h.case_name = g.case_name; h.level = g.level;
    for (int b : {2, 3}) { const Block& B = g.blocks[b]; Block K(B.ni, nk, B.nk); for (int q = 0; q < B.nk; ++q) for (int l = 0; l < nk; ++l) for (int i = 0; i < B.ni; ++i) K.at(i, l, q) = B.at(i, key[l], q); h.blocks.push_back(std::move(K)); }
    const std::vector<Block> before = h.blocks;
    const double s0 = 1e-4, s9 = 3e-2;
    auto back = [&](int b, int i) { return b == 0 ? i < m + 10 || i > n - 10 : i < 10; };
    Mender mender(h, [](int c, const std::function<void(int)>& f) { parallel(c, f); },
                  [&](int b, int i, int l, int) { return !back(b, i) || out[key[l + 1]] <= s0 || out[key[l]] >= s9 ? -1.0 : key[l + 1] < nJ / 3 + 3 ? T("JN") : 0.25; },
                  [&](int b, int i, int l, int) { return !back(b, i) || out[key[l]] <= s0 || out[key[l]] >= s9; });
    Mender::Options o;
    o.rings = 8; o.rounds = 300; o.keep = T("KEEP"); o.push = 1.1; o.hold = 10; o.most = 1e4; o.spacing = [&](int, int, int l, int) { return out[key[l + 1]] - out[key[l]]; }; mender.run(o);
    int first = nk, last = 0;
    auto moved = [&](int b, int i, int l, int q) { return norm(sub(h.blocks[b].at(i, l, q), before[b].at(i, l, q))) > 0; };
    for (int b : {0, 1}) for (int q = 0; q < h.blocks[b].nk; ++q) for (int l = 0; l < nk; ++l) for (int i = 0; i < h.blocks[b].ni; ++i) if (moved(b, i, l, q)) { first = std::min(first, l); last = std::max(last, l); }
    if (first == nk) return;
    first = std::max(0, first - 1); last = std::min(nk - 1, last + 1);
    const double s1 = out[key[1]]; Vec tau(nk); for (int l = 0; l < nk; ++l) tau[l] = std::log1p(out[key[l]] / s1);
    // Natural cubic spline through the keys; value at any layer.
    auto spline = [&](const std::vector<Vec3>& p) {
      std::vector<Vec3> M(nk, Vec3{0, 0, 0}); std::vector<Vec3> d(nk, Vec3{0, 0, 0}); Vec c(nk, 0.0);
      for (int l = 1; l + 1 < nk; ++l) {
        const double a = tau[l] - tau[l - 1], b = tau[l + 1] - tau[l], w = 2 * (a + b) - a * c[l - 1]; c[l] = b / w;
        Vec3 r = add({0, 0, 0}, sub(add({0, 0, 0}, sub(p[l + 1], p[l]), 1 / b), add({0, 0, 0}, sub(p[l], p[l - 1]), 1 / a)), 6); d[l] = add({0, 0, 0}, add(r, d[l - 1], -a), 1 / w);
      }
      for (int l = nk - 2; l > 0; --l) M[l] = add(d[l], M[l + 1], -c[l]);
      return M;
    };
    auto value = [&](const std::vector<Vec3>& p, const std::vector<Vec3>& M, int l) {
      const double t = std::log1p(out[l] / s1); int k = 0; while (k + 2 < nk && tau[k + 1] < t) ++k;
      const double H = tau[k + 1] - tau[k], a = (tau[k + 1] - t) / H, b = 1 - a;
      return add(add(add(add({0, 0, 0}, p[k], a), p[k + 1], b), M[k], (a * a * a - a) * H * H / 6), M[k + 1], (b * b * b - b) * H * H / 6);
    };
    const RoundTip& R = *round; const Block& sheet = g.blocks[1];
    auto line = [&](int b, int i, int q, int rim) {
      bool any = false; std::vector<Vec3> p(nk), e(nk);
      for (int l = 0; l < nk; ++l) { any |= moved(b, i, l, q); p[l] = h.blocks[b].at(i, l, q); e[l] = sheet.at(rim, 0, key[l]); }
      if (!any) return;
      const auto M = spline(p), Me = spline(e); const double rho = norm(sub(p[0], R.e[rim]));
      for (int l = key[first] + 1; l < key[last]; ++l) {
        const double r = rho / out[l], z = 1 / (1 + r * r);  // next to the sheet the spline's small error must be the sheet's
        g.blocks[b + 2].at(i, l, q) = add(value(p, M, l), sub(sheet.at(rim, 0, l), value(e, Me, l)), z);
      }
      Block& K = g.blocks[b + 2]; for (int l = 0; l < nk; ++l) K.at(i, key[l], q) = p[l];
    };
    parallel(n, [&](int i) { for (int q = 1; q <= nr; ++q) line(0, i, q, i); });
    parallel(nx + 1, [&](int c) { for (int q = 1; q < m; ++q) if (c > 0 && c < nx) line(1, c, q, q <= S.half ? m + c : n - c); });
    share();
    // A short second fit on all layers of that region, now with the spacing along the lines held to a smooth law.
    const int from = std::max(3, key[first] - 8), end = std::min(nJ - 2, key[last] + 2); auto ratio = [&](int b, int i, int q, int l) { return norm(sub(g.blocks[b].at(i, l + 1, q), g.blocks[b].at(i, l, q))) / (out[l + 1] - out[l]); };
    std::vector<std::array<double, 2>> r3(size_t(n + 1) * (nr + 1)), r4(size_t(nx + 1) * (m + 1));
    auto mean = [&](int b, int i, int q) { double len = 0; for (int l = from; l < end; ++l) len += ratio(b, i, q, l) * (out[l + 1] - out[l]); return std::array<double, 2>{ratio(b, i, q, from), len / (out[end] - out[from])}; };
    for (int q = 0; q <= nr; ++q) for (int i = 0; i <= n; ++i) r3[i + size_t(n + 1) * q] = mean(2, i, q);
    for (int q = 0; q <= m; ++q) for (int c = 0; c <= nx; ++c) r4[c + size_t(nx + 1) * q] = mean(3, c, q);
    const int wide = int(T("ZONE") * S.half / 5); auto zone = [&](int b, int i) { return b == 2 ? i < m + wide || i >= n - wide : b == 3 && i < wide; };
    Mender fine(g, [](int c, const std::function<void(int)>& f) { parallel(c, f); },
                [&](int b, int i, int l, int) { return !zone(b, i) || l < from || l >= end ? -1.0 : l < nJ / 3 + 2 ? T("FN") : 0.2; }, [](int, int, int, int) { return false; });
    Mender::Options f; f.all = true; f.rings = 0; f.rounds = T("FR"); f.keep = o.keep; f.push = 1.1; f.most = 30; f.hold = T("HOLD"); f.steady = T("ST");
    f.spacing = [&](int b, int i, int l, int q) { const auto& r = b == 2 ? r3[i + size_t(n + 1) * q] : r4[i + size_t(nx + 1) * q]; return (out[l + 1] - out[l]) * (r[0] + (r[1] - r[0]) * smooth01(std::log(out[l + 1] / out[from]) / std::log(out[end] / out[from]))); };
    fine.run(f);
    // Along each line, move nodes just enough to keep the growth below the limit in the layers near the wall.
    auto even = [&](Block& K, int i, int q) { return even_line(nJ / 3 + 3, nJ, T("LAYERT"), [&](int l) -> Vec3& { return K.at(i, l, q); }, whole(&K == &g.blocks[2] ? i : m + i)); };
    auto all_even = [&] {
      parallel(n, [&](int i) { for (int q = 1; q <= nr; ++q) even(g.blocks[2], i, q); });
      parallel(nx + 1, [&](int c) { if (c > 0 && c < nx) for (int q = 1; q < m; ++q) even(g.blocks[3], c, q); });
      share();
    };
    all_even();
    // What is left: cells ahead of the nose in the far field, and any cell the last step has upset.
    for (int k = 0; k < 6; ++k) {
      Mender last_(g, [](int c, const std::function<void(int)>& f) { parallel(c, f); }, [&](int b, int, int l, int) { return b < 1 ? -1.0 : b >= 2 && l < nJ / 3 + 1 ? 0.345 : b >= 2 && l < nJ / 2 ? (S.base >= 12 ? T("LAST") : 0.18) : 0.18; }, [](int, int, int, int) { return false; }, true);
      Mender::Options e; e.rings = 3; e.rounds = 60; e.keep = 0.3; e.push = 1.1; e.most = 100; e.steady = 300; e.loose = [&](int b, int, int l, int) { return b >= 2 && l == nJ - 1; };
      if (last_.run(e) == -1) break;                       // nothing to do
      all_even();
    }
  }

  void patches() {
    const int m = 2 * S.half, n = ni - 1, nx = half - m, nJ = S.kout + 1, r = S.ring + 1, K1 = S.kin + 1;
    auto bc = [&](const char* type, Side s, const char* wall = "") { g.patches.push_back({type, s, {}, false, wall}); };
    auto join = [&](Side s, Side t, bool swap) { g.patches.push_back({"ONE_TO_ONE", s, t, swap, ""}); };
    bc("WALL", {1, JMIN, 1, K1, 1, ni}, "wing");
    bc("WALL", {1, KMIN, 1, ni, 1, nj}, "fuselage");
    bc("WALL", {3, JMIN, 1, r, 1, ni}, "wing_tip");
    bc("WALL", {4, JMIN, 1, m + 1, 1, nx + 1}, "wing_tip");
    bc("Symmetry-Y", {1, JMAX, 1, K1, 1, ni});
    bc("Symmetry-Y", {2, JMAX, 1, nJ, 1, ni});
    bc("FARFIELD", {2, KMAX, 1, ni, 1, nj});
    bc("FARFIELD", {3, JMAX, 1, r, 1, ni});
    bc("FARFIELD", {4, JMAX, 1, m + 1, 1, nx + 1});
    join({1, KMAX, 1, ni, 1, nj}, {2, KMIN, 1, ni, 1, nj}, false);
    join({1, IMIN, 1, nj, 1, K1}, {1, IMAX, 1, nj, 1, K1}, false);
    join({2, IMIN, 1, nj, 1, nJ}, {2, IMAX, 1, nj, 1, nJ}, false);
    join({3, IMIN, 1, nJ, 1, r}, {3, IMAX, 1, nJ, 1, r}, false);
    join({2, JMIN, 1, nJ, 1, ni}, {3, KMIN, 1, ni, 1, nJ}, true);
    join({3, KMAX, 1, m + 1, 1, nJ}, {4, IMIN, 1, nJ, m + 1, 1}, true);
    join({3, KMAX, m + 1, m + nx + 1, 1, nJ}, {4, KMIN, 1, nx + 1, 1, nJ}, false);
    join({3, KMAX, m + nx + 1, 2 * m + nx + 1, 1, nJ}, {4, IMAX, 1, nJ, 1, m + 1}, true);
    join({3, KMAX, 2 * m + nx + 1, n + 1, 1, nJ}, {4, KMAX, nx + 1, 1, 1, nJ}, false);
  }
};

#ifndef GENWB3D_AS_PART
void report(const Grid& g) {
  std::printf("%s %s: %lld cells in %zu blocks\n", g.case_name.c_str(), g.level.c_str(), (long long)g.cells(), g.blocks.size());
  const Block &A = g.blocks[0], &B = g.blocks[1]; const int n = A.ni - 1, jn = (A.nj - 1) * 45 / 96, kn = (A.nk - 1) * 45 / 108, kt = (B.nk - 1) * 42 / 72;
  quality(g, [&](int b, int, int j, int k) { return b == 0 ? j < jn || k < kn : b == 1 ? j < jn && k < kt : j < kt; });
  growth(g, "wing, normal, boundary layer", 0, 1, 0, n, 0, jn, 0, A.nk - 1);
  growth(g, "wing, normal, all", 0, 1, 0, n, 0, A.nj - 1, 0, A.nk - 1);
  growth(g, "fuselage, normal, boundary layer", 0, 2, 0, n, 0, A.nj - 1, 0, kn);
  growth(g, "k lines, body to tip", 0, 2, 0, n, 0, A.nj - 1, 0, A.nk - 1);
  growth(g, "wing surface, streamwise", 0, 0, 0, n, 0, 0, 0, A.nk - 1);
  growth(g, "past tip, near cap", 1, 2, 0, n, 0, 0, 0, kt);
  growth(g, "past tip, all", 1, 2, 0, n, 0, B.nj - 1, 0, B.nk - 1);
  growth(g, "symmetry line on the body", 0, 0, 0, n, A.nj - 1, A.nj - 1, 0, 0);
}
#endif
}  // namespace

#ifndef GENWB3D_AS_PART                                  // gentail3d.cpp includes this file for the wing sections and the cap pattern
int main(int argc, char** argv) try {
  if (argc < 4) { std::cerr << "usage: genwb3d <crm_wb|wb_standin> <coarse|medium|fine> <grids root> [NAME=value ...] [tip: blocks 2 to 4 only, to tip.x] [root: block 1 only, to root.x] [shell numbers: only report on these, write no grid]\n"; return 2; }
  std::string name = argv[1], level = argv[2];
  std::unique_ptr<Airplane> shape;
  if (name == "wb_standin") shape = std::make_unique<StandInWingBody>();
  else if (name == "crm_wb") shape = std::make_unique<CrmWingBody>();
  else throw std::runtime_error("no geometry for " + name + "; add a class derived from Airplane");
  const bool standin = name == "wb_standin";
  Tune tune = standin ? kStandIn : level == "display" ? kCrmDisplay : level.rfind("fine", 0) == 0 ? kCrmFine : kCrm; std::vector<int> only; bool b_tip = false, b_root = false;
  for (int a = 4; a < argc; ++a) {
    std::string w = argv[a]; size_t e = w.find('=');
    if (w == "tip") b_tip = true;
    else if (w == "root") b_root = true;
    else if (e == w.npos) only.push_back(std::atoi(argv[a]) - 1);
    else if (!tune.count(w.substr(0, e))) throw std::runtime_error("no setting named " + w.substr(0, e));
    else tune[w.substr(0, e)] = std::stod(w.substr(e + 1));
  }
  auto t0 = std::chrono::steady_clock::now();
  Builder b(*shape, name, level, tune);
  b.only = only; b.tip_only = b_tip; b.root_only = b_root;
  b.run();
  if (!only.empty()) return 0;
  if (b_tip || b_root) {                                   // only the points of the blocks asked for, with stubs for the others
    for (int q = 0; q < 4; ++q) if ((q == 0) == b_tip) b.g.blocks[q] = Block(2, 2, 2);
    std::ofstream f(b_tip ? "tip.x" : "root.x", std::ios::binary); int nb = 4; f.write((char*)&nb, 4);
    for (const Block& q : b.g.blocks) for (int v : {q.ni, q.nj, q.nk}) f.write((char*)&v, 4);
    for (const Block& q : b.g.blocks) for (double Vec3::*c : {&Vec3::x, &Vec3::y, &Vec3::z}) for (const Vec3& v : q.p) f.write((char*)&(v.*c), 8);
    return 0;
  }
  if (standin) std::printf("STAND-IN GEOMETRY: analytic fuselage and conical wing with transport-like proportions. This is not the NASA CRM.\n");
  size_t kw = size_t(std::min_element(b.flux.begin(), b.flux.end()) - b.flux.begin());
  std::printf("smallest line flux relative to the mean: %.3g on key shell %zu (must be positive)\n", b.flux[kw], kw + 1);
  Grid g = std::move(b.g);
  report(g);
  check_patches(g);
  join_jump(g);
  if (g.cells() >= (level == "display" ? kMostDisplay : kMostCells)) throw std::runtime_error("over the limit: " + std::to_string(g.cells()) + " cells");
  std::string dir = write_grid(g, argv[3]);
  if (standin) std::ofstream(dir + "/STAND-IN.txt") << "Stand-in geometry: analytic fuselage and conical wing, transport-like proportions, reference chord 1. This is NOT the NASA CRM.\n"
                                                        "Do not compare results on this mesh with CRM data.\n";
  std::printf("written to %s in %.1f s\n", dir.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
} catch (const std::exception& e) { std::cerr << "genwb3d: " << e.what() << '\n'; return 1; }
#endif
