// Wing-body geometry as genwb3d.cpp sees it, and the analytic stand-in. THE STAND-IN IS NOT THE NASA CRM.
#pragma once
#include <functional>
#include <map>

#include "../../model/shape.hpp"
#include "wing3d.hpp"

namespace mesh {
// Same calls as shape::Surface: u, v in [0,1], normals into the air.
struct Surface3 {
  struct Projection { double u, v; Vec3 point; double distance; };
  virtual ~Surface3() = default;
  virtual Vec3 point(double u, double v) const = 0;
  virtual Vec3 normal(double u, double v) const = 0;
  virtual Projection project(const Vec3& p) const = 0;
};

// A surface read from model/shapes/NAME.bsp.
struct ShapeSurface : Surface3 {
  const shape::Surface& s;
  explicit ShapeSurface(const shape::Surface& q) : s(q) {}
  static Vec3 v3(const shape::Vec3& a) { return {a[0], a[1], a[2]}; }
  Vec3 point(double u, double v) const override { return v3(s.point(u, v)); }
  Vec3 normal(double u, double v) const override { return v3(s.normal(u, v)); }
  Projection project(const Vec3& p) const override { auto r = s.project({p.x, p.y, p.z}); return {r.u, r.v, v3(r.point), r.distance}; }
};

// Smooth convex body around which the shells of the mesh are built: half ellipse, cylinder, half ellipse, on a bent axis.
// It only has to be close to the fuselage; points are then projected to the real one.
struct ReferenceBody {
  double R, Ln, Lc, La;                       // radius; nose, cylinder and aft length; nose tip at x = 0
  std::function<double(double)> axis;         // height of the centre line at x
  double x0 = 0;                              // where the nose tip lies in the airplane's own coordinates
  double length() const { return Ln + Lc + La; }
};

struct Airplane {
  virtual ~Airplane() = default;
  virtual const WingSurface& wing() const = 0;    // section(y, s) may start inside the body; s = 1 and s = -1 are the two base corners
  virtual const Surface3& fuselage() const = 0;
  virtual ReferenceBody body() const = 0;
  // Span position at which the wing starts on the body, the same for all nodes, or a negative number if the wing starts
  // inside the body; the generator then finds the wing-body line itself.
  virtual double y_root() const { return -1; }
  // Round tip cap: u runs from the nose (0) to the trailing edge (1), v from the lower (0) to the upper rim (1). Null: flat tip.
  virtual const Surface3* cap() const { return nullptr; }
  // Upper and lower corner of a tail that ends in an edge standing on the symmetry plane; empty if it ends in a point.
  virtual std::vector<Vec3> tail_edge() const { return {}; }
};

// Conical wing: straight leading and trailing edge, NACA 0012 with a base 0.5% chord thick, constant dihedral.
struct StandInWing : WingSurface {
  double span = 4.19, c0 = 1.50, c1 = 0.37, x0 = 3.05, z0 = -0.20, tan_le = std::tan(37.0 * M_PI / 180), tan_d = std::tan(5.0 * M_PI / 180);
  double tc = 0.12, tc_tip = 0.12, base = 0.005;     // thickness ratio at centre and tip; base thickness over chord
  double chord(double y) const { return c0 + (c1 - c0) * y / span; }
  double y_tip() const override { return span; }
  Vec3 section(double y, double s) const override {
    double c = chord(y), r = std::abs(s), x = r * r, t = tc + (tc_tip - tc) * y / span;
    double h = t / 0.12 * 0.594689181 * (0.298222773 * r - x * (0.127125232 + x * (0.357907906 - x * (0.291984971 - 0.105174606 * x))));
    if (r >= 1) h = 0;
    h += 0.5 * base * x;
    return {x0 + tan_le * y + c * x, y, z0 + tan_d * y + (s < 0 ? -c : c) * h};
  }
  double cap(double, double) const override { return span; }
};

// Fuselage: ellipse nose, cylinder, ellipse aft body with upsweep; the section is 5% taller than wide.
struct StandInFuselage : Surface3 {
  ReferenceBody b; double tall = 1.05;
  explicit StandInFuselage(const ReferenceBody& r) : b(r) {}
  // u runs over the meridian from nose to tail, v from keel to crown on the y >= 0 side.
  Vec3 at(double u, double th, Vec3* du = nullptr, Vec3* dt = nullptr) const {
    double x, r, dx, dr;
    if (u < 0.3) { double a = u / 0.3 * M_PI / 2, q = M_PI / 0.6; x = b.Ln * (1 - std::cos(a)); r = b.R * std::sin(a); dx = b.Ln * std::sin(a) * q; dr = b.R * std::cos(a) * q; }
    else if (u <= 0.6) { x = b.Ln + (u - 0.3) / 0.3 * b.Lc; r = b.R; dx = b.Lc / 0.3; dr = 0; }
    else { double a = (u - 0.6) / 0.4 * M_PI / 2, q = M_PI / 0.8; x = b.Ln + b.Lc + b.La * std::sin(a); r = b.R * std::cos(a); dx = b.La * std::cos(a) * q; dr = -b.R * std::sin(a) * q; }
    double e = 1e-6, za = b.axis(x), dz = (b.axis(x + e) - b.axis(x - e)) / (2 * e);
    if (du) *du = {dx, dr * std::cos(th), dr * tall * std::sin(th) + dz * dx};
    if (dt) *dt = {0, -r * std::sin(th), r * tall * std::cos(th)};
    return {x, r * std::cos(th), za + r * tall * std::sin(th)};
  }
  Vec3 point(double u, double v) const override { return at(u, (v - 0.5) * M_PI); }
  Vec3 normal(double u, double v) const override {
    Vec3 a, c; at(std::clamp(u, 1e-7, 1 - 1e-7), (v - 0.5) * M_PI, &a, &c);
    Vec3 n = cross3(a, c); double m = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
    return {-n.x / m, -n.y / m, -n.z / m};
  }
  Projection project(const Vec3& p) const override {
    double u, th;
    if (p.x < b.Ln) u = 0.3 * std::acos(std::clamp(1 - p.x / b.Ln, 0.0, 1.0)) / (M_PI / 2);
    else if (p.x < b.Ln + b.Lc) u = 0.3 + 0.3 * (p.x - b.Ln) / b.Lc;
    else u = 0.6 + 0.4 * std::asin(std::clamp((p.x - b.Ln - b.Lc) / b.La, 0.0, 1.0)) / (M_PI / 2);
    th = std::atan2((p.z - b.axis(p.x)) / tall, std::max(p.y, 0.0));
    auto d3 = [](const Vec3& a, const Vec3& c) { return a.x * c.x + a.y * c.y + a.z * c.z; };
    Vec3 q = at(u, th); auto dist2 = [&](const Vec3& a) { return (a.x - p.x) * (a.x - p.x) + (a.y - p.y) * (a.y - p.y) + (a.z - p.z) * (a.z - p.z); };
    double best = dist2(q);
    for (int it = 0; it < 80; ++it) {                 // Gauss-Newton with step halving, one direction at a time at the poles
      Vec3 a, c; at(u, th, &a, &c);
      Vec3 r{p.x - q.x, p.y - q.y, p.z - q.z};
      double A = d3(a, a), B = d3(a, c), C = d3(c, c), f = d3(a, r), g = d3(c, r), det = A * C - B * B, du, dt;
      if (det <= 1e-12 * A * C || C < 1e-20) { du = A > 0 ? f / A : 0; dt = 0; } else { du = (f * C - g * B) / det; dt = (g * A - f * B) / det; }
      bool moved = false;
      for (double k = 1; k > 1e-8; k /= 2) {
        double un = std::clamp(u + k * du, 0.0, 1.0), tn = std::clamp(th + k * dt, -M_PI / 2, M_PI / 2);
        Vec3 w = at(un, tn); double e = dist2(w);
        if (e < best) { moved = std::abs(un - u) + std::abs(tn - th) > 1e-15; u = un; th = tn; q = w; best = e; break; }
      }
      if (!moved) break;
    }
    return {u, th / M_PI + 0.5, q, std::sqrt(best)};
  }
  static Vec3 cross3(const Vec3& a, const Vec3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
};

// Transport-like proportions with reference chord 1: fuselage 9 long and 0.86 wide, low wing, half span 4.19.
struct StandInWingBody : Airplane {
  StandInWing w;
  StandInFuselage f{make_body()};
  static ReferenceBody make_body() {
    ReferenceBody b{0.43, 1.6, 4.0, 3.4, {}};
    b.axis = [](double x) { double t = std::clamp((x - 5.6) / 3.4, 0.0, 1.5); return 0.18 * t * t * t; };
    return b;
  }
  const WingSurface& wing() const override { return w; }
  const Surface3& fuselage() const override { return f; }
  ReferenceBody body() const override { return f.b; }
};

// Several patches seen as one surface: u holds 2 * patch + u.
struct GroupSurface : Surface3 {
  const shape::Group& g;
  explicit GroupSurface(const shape::Group& q) : g(q) {}
  static int patch(double& u) { int p = int(u / 2); u -= 2 * p; return p; }
  Vec3 point(double u, double v) const override { int p = patch(u); return ShapeSurface::v3(g.point(p, u, v)); }
  Vec3 normal(double u, double v) const override { int p = patch(u); return ShapeSurface::v3(g.normal(p, u, v)); }
  Projection project(const Vec3& p) const override { auto r = g.project({p.x, p.y, p.z}); return {2 * r.patch + r.u, r.v, ShapeSurface::v3(r.point), r.distance}; }
};

// NASA Common Research Model, wing and body, from model/shapes/crm_wb.bsp. Lengths in reference chords.
// The wing starts on the body at v = 0, which is not a plane y = const. "Span position" y below is a label for v: the true y
// of the middle of the lower surface at that v. From v = 0.05 on it is the true y of the whole section to 4e-5.
struct CrmWingBody : Airplane {
  shape::Geometry g;
  struct Wing : WingSurface {
    const shape::Surface& s; std::vector<double> ys;
    static constexpr int N = 2000;
    explicit Wing(const shape::Surface& q) : s(q) { for (int m = 0; m <= N; ++m) ys.push_back(label(double(m) / N)); }
    double label(double v) const { return s.point(0.25, v)[1]; }
    double v_at(double y) const {
      if (y >= ys[N]) return 1;
      if (y <= ys[0]) return 0;
      int m = std::clamp(int(std::upper_bound(ys.begin(), ys.end(), y) - ys.begin()) - 1, 0, N - 1);
      double v = (m + (y - ys[m]) / (ys[m + 1] - ys[m])) / N;
      for (int it = 0; it < 4; ++it) { shape::Vec3 d; double e = y - s.point(0.25, v, nullptr, &d)[1]; v = std::clamp(v + e / d[1], 0.0, 1.0); if (std::abs(e) < 1e-16) break; }
      return v;
    }
    double y_tip() const override { return ys[N]; }
    Vec3 section(double y, double a) const override { return ShapeSurface::v3(s.point(0.5 + 0.5 * a, v_at(y))); }
    double cap(double, double) const override { return ys[N]; }
  } w;
  GroupSurface f;
  ShapeSurface c;
  std::vector<Vec3> tail;
  explicit CrmWingBody(const std::string& file = "model/shapes/crm_wb.bsp")
      : g(shape::load(file)), w(g.surfaces.at("wing")), f(g.groups.at("fuselage")), c(g.surfaces.at("wing_tip")) {
    for (const char* e : {"body_top", "body_bottom"}) tail.push_back(ShapeSurface::v3(g.edges.at(e).point(1)));
  }
  const WingSurface& wing() const override { return w; }
  const Surface3& fuselage() const override { return f; }
  const Surface3* cap() const override { return &c; }
  double y_root() const override { return w.ys[0]; }
  std::vector<Vec3> tail_edge() const override { return tail; }
  ReferenceBody body() const override {
    ReferenceBody b{0.4424, 1.45, 0, 2.75, {}};
    b.x0 = 0.33539; b.Lc = tail[0].x - b.x0 - b.Ln - b.La;
    double zt = 0.5 * (tail[0].z + tail[1].z), xt = b.length();
    // The nose lies below and the tail above the middle of the cabin.
    b.axis = [zt, xt](double x) {
      double soft = 0.25 * std::log1p(std::exp((x - xt + 2.55) / 0.25)), end = 0.25 * std::log1p(std::exp(2.55 / 0.25));
      return 0.8018 - 0.0839 * std::exp(-x * x / 0.36) + (zt - 0.8018) * soft / end;
    };
    return b;
  }
};
}  // namespace mesh
