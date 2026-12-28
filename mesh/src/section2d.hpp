// Airfoil sections for the 2-D tools: NACA 0012 by formula, anything else from the model team's B-spline file.
#pragma once
#include <filesystem>
#include <memory>
#include <string>
#include "../../model/shape.hpp"
#include "cmesh2d.hpp"

namespace mesh {
// NASA's sharp-trailing-edge NACA 0012 (PLAN.md 3.1). With x = t^2 the section is smooth in t at the nose.
inline Section naca0012() {
  Section s;
  s.point = [](double u) {
    double t = 1 - 2 * u, a = std::abs(t), x = t * t;
    if (a == 1) return Cplx(1.0, 0.0);
    double z = 0.594689181 * (0.298222773 * a - 0.127125232 * x - 0.357907906 * x * x + 0.291984971 * x * x * x
                              - 0.105174606 * x * x * x * x);
    return Cplx(x, t < 0 ? -z : z);
  };
  double a = 0.594689181 * 0.298222773;
  s.nose_radius = a * a / 2;
  s.symmetric = true;
  double close = 0.594689181 * (0.298222773 - 0.127125232 - 0.357907906 + 0.291984971 - 0.105174606);
  if (std::abs(close) > 1e-12) throw std::runtime_error("section does not close at x = 1");
  return s;
}

// The file runs lower trailing edge (t = 0) -> leading edge -> upper trailing edge (t = 1); Section runs the other way.
inline Section bspline_section(const std::string& path) {
  if (!std::filesystem::exists(path))
    throw std::runtime_error("no section file " + path + " (the model team writes it with: python3 -m model.export <name>)");
  auto g = std::make_shared<shape::Geometry>(shape::load(path));
  if (!g->curves.count("airfoil")) throw std::runtime_error(path + ": no curve named airfoil");
  if (!g->on.count("leading_edge") || !g->on["leading_edge"].count("airfoil"))
    throw std::runtime_error(path + ": no record 'on leading_edge airfoil'");
  const shape::Curve* c = &g->curves.at("airfoil");
  double t_le = g->on["leading_edge"]["airfoil"].point(0)[0];
  shape::Vec3 lo = c->point(0), up = c->point(1), le = c->point(t_le);
  double gap = std::hypot(up[0] - lo[0], up[2] - lo[2]);
  if (gap > 1e-9) {
    char m[200];
    std::snprintf(m, sizeof m, ": blunt trailing edge, %.3g thick; only sharp trailing edges can be meshed for now", gap);
    throw std::runtime_error(path + m);
  }
  if (std::abs(up[0] - 1) > 2e-3 || std::hypot(le[0], le[2]) > 2e-3)
    throw std::runtime_error(path + ": expected chord 1 with the leading edge at the origin");
  Section s;
  Cplx te(up[0], up[2]);
  s.point = [g, c, te](double u) {
    if (u <= 0 || u >= 1) return te;
    shape::Vec3 p = c->point(1 - u);
    return Cplx(p[0], p[2]);
  };
  s.u_le = 1 - t_le;
  // radius of curvature at the leading edge from first and second derivatives
  shape::Vec3 a, b, d; double e = 1e-5;
  c->point(t_le, &d); c->point(t_le - e, &a); c->point(t_le + e, &b);
  double kap = (d[0] * (b[2] - a[2]) - d[2] * (b[0] - a[0])) / (2 * e) / std::pow(std::hypot(d[0], d[2]), 3);
  s.nose_radius = 1 / std::abs(kap);
  if (!(s.nose_radius > 1e-4 && s.nose_radius < 0.2)) throw std::runtime_error(path + ": unusable leading-edge radius");
  return s;
}

// shapes/<name>.bsp below the current folder, or below the folder that holds this checkout's mesh/bin.
inline std::string shape_path(const std::string& name, const char* argv0) {
  std::string rel = "model/shapes/" + name + ".bsp";
  if (std::filesystem::exists(rel)) return rel;
  auto far = std::filesystem::path(argv0).parent_path() / "../.." / rel;
  return std::filesystem::exists(far) ? far.string() : rel;
}
}  // namespace mesh
