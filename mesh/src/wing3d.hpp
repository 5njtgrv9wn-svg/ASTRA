// Wing geometry as the 3-D generator sees it. Replace the stand-in by any class with the same interface.
#pragma once
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "grid.hpp"

namespace mesh {
struct WingSurface {
  virtual ~WingSurface() = default;
  virtual double y_tip() const = 0;
  // Section point at span position y, 0 <= y <= y_tip. s runs from +1 (upper trailing edge) through 0 (leading edge)
  // to -1 (lower trailing edge), with x/c close to s^2 so that the nose is smooth in s. s = 1 and s = -1 must agree.
  virtual Vec3 section(double y, double s) const = 0;
  // Height y of the tip cap above (x, z), for points inside the tip section.
  virtual double cap(double x, double z) const = 0;
};

// STAND-IN, NOT THE ONERA M6: straight-tapered wing with the M6's root chord, semispan and half area,
// NACA 0012 sections (sharp trailing edge, PLAN.md 3.1), no twist, flat closed tip.
struct M6StandIn : WingSurface {
  static constexpr double semispan = 1.47602, half_area = 1.15315, sweep_le_deg = 30.0;
  double taper = 2 * half_area / semispan - 1;
  double chord(double y) const { return 1 + (taper - 1) * y / semispan; }
  double x_le(double y) const { return y * std::tan(sweep_le_deg * M_PI / 180); }
  double y_tip() const override { return semispan; }
  Vec3 section(double y, double s) const override {
    double c = chord(y), r = std::abs(s), x = r * r;
    double t = 0.594689181 * (0.298222773 * r - x * (0.127125232 + x * (0.357907906 - x * (0.291984971 - 0.105174606 * x))));
    if (r >= 1) t = 0;
    return {x_le(y) + c * x, y, (s < 0 ? -c : c) * t};
  }
  double cap(double, double) const override { return semispan; }
};

// Wing sampled into a text file, for geometry coming from model/ (Python). Format, whitespace separated:
//   nstations ns            (ns odd)
//   per station:  y, then ns pairs "x z" at s = 1 - 2 m/(ns-1), m = 0..ns-1
// Stations must rise from 0 to y_tip. The cap is taken as flat. Four-point Lagrange interpolation both ways.
struct SampledWing : WingSurface {
  int nk = 0, ns = 0;
  std::vector<double> ys, xs, zs;
  explicit SampledWing(const std::string& path) {
    std::ifstream f(path);
    if (!(f >> nk >> ns) || nk < 4 || ns < 9 || ns % 2 == 0) throw std::runtime_error("bad wing sample file " + path);
    for (int k = 0; k < nk; ++k) {
      double y, x, z; f >> y; ys.push_back(y);
      for (int m = 0; m < ns; ++m) { f >> x >> z; xs.push_back(x); zs.push_back(z); }
    }
    if (!f) throw std::runtime_error("short wing sample file " + path);
  }
  static void weights(const double* t, double v, double* w) {
    for (int a = 0; a < 4; ++a) { w[a] = 1; for (int b = 0; b < 4; ++b) if (b != a) w[a] *= (v - t[b]) / (t[a] - t[b]); }
  }
  double y_tip() const override { return ys.back(); }
  Vec3 section(double y, double s) const override {
    int k = int(std::upper_bound(ys.begin(), ys.end(), y) - ys.begin()) - 2;
    k = std::clamp(k, 0, nk - 4);
    double u = (1 - s) * (ns - 1) / 2; int m = std::clamp(int(u) - 1, 0, ns - 4);
    double wk[4], wm[4], t[4] = {double(m), m + 1., m + 2., m + 3.};
    weights(&ys[k], y, wk); weights(t, u, wm);
    Vec3 p{0, y, 0};
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) {
      size_t q = size_t(k + a) * ns + m + b; double w = wk[a] * wm[b];
      p.x += w * xs[q]; p.z += w * zs[q];
    }
    return p;
  }
  double cap(double, double) const override { return ys.back(); }
};
}  // namespace mesh
