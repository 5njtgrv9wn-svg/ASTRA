// Random inputs for the physics tests (C++ only).
#pragma once
#include <random>
#include "physics_cases.h"

struct Rng {
  std::mt19937_64 g;
  explicit Rng(unsigned s) : g(s) {}
  double operator()(double a, double b) { return a + (b - a) * (double)(g() >> 11) * 0x1.0p-53; }
  double log(double a, double b) { return std::exp((*this)(std::log(a), std::log(b))); }
};

inline Params<double> make_params(bool inc) {
  Params<double> P{};
  P.gamma = 1.4;
  P.p_inf = inc ? 0 : 1 / 1.4;
  P.prandtl = 0.72;
  P.prandtl_t = 0.9;
  P.mu_inf = inc ? 1 / 6e6 : 0.85 / 5e6;
  P.suth = 198.6 / 460;
  P.beta = 3;
  P.entropy_fix = 0.05;
  P.k_inf = 9e-9;
  P.om_inf = P.k_inf / (0.009 * P.mu_inf);
  P.incompressible = inc;
  P.sst_vorticity = 0; P.a1 = 0.31;
  P.limiter = 1;
  P.mach = inc ? 0.15 : 0.84;
  return P;
}
inline Vec3<double> rand_normal(Rng& r) {
  for (;;) {
    double x = r(-1, 1), y = r(-1, 1), z = r(-1, 1), s = std::sqrt(x * x + y * y + z * z);
    if (s > 0.1 && s <= 1) return {x / s, y / s, z / s};
  }
}
inline Prim<double> rand_prim(Rng& r, bool inc) {
  Prim<double> q;
  q.rho = inc ? 1 : r(0.4, 1.6);
  q.u = r(-1.6, 1.6);
  q.v = r(-1.6, 1.6);
  q.w = r(-1.6, 1.6);
  q.dp = inc ? r(-1, 1) : r(-0.45, 0.6);
  q.k = r.log(1e-9, 1e-2);
  q.om = r.log(1e-1, 1e8);
  return q;
}
// Velocity gradients and wall distance span the boundary layer and the outer flow.
inline CaseIn<double> rand_case(Rng& r, bool inc) {
  CaseIn<double> c;
  c.P = make_params(inc);
  c.P.sst_vorticity = r(0, 1) > 0.5;
  c.L = rand_prim(r, inc);
  c.R = rand_prim(r, inc);
  c.n = rand_normal(r);
  c.area = r.log(1e-6, 1e2);
  c.mu = c.P.mu_inf * r(0.7, 1.4);
  c.mut = c.mu * r.log(1e-3, 1e4);
  c.d = r.log(1e-6, 50);
  auto v3 = [&](double s) { return Vec3<double>{r(-s, s), r(-s, s), r(-s, s)}; };
  double s = r.log(1e-3, 1e5);
  c.g.u = v3(s); c.g.v = v3(s); c.g.w = v3(s); c.g.t = v3(s);
  c.g.k = v3(c.L.k / c.d);
  c.g.om = v3(c.L.om / c.d);
  return c;
}
template <class T> Prim<T> cast(Prim<double> q) {
  return {T(q.rho), T(q.u), T(q.v), T(q.w), T(q.dp), T(q.k), T(q.om)};
}
template <class T> Vec3<T> cast(Vec3<double> v) { return {T(v.x), T(v.y), T(v.z)}; }
template <class T> Grad<T> cast(Grad<double> g) {
  return {cast<T>(g.u), cast<T>(g.v), cast<T>(g.w), cast<T>(g.t), cast<T>(g.k), cast<T>(g.om)};
}
template <class T> Params<T> cast(Params<double> p) {
  return {T(p.gamma), T(p.p_inf), T(p.prandtl), T(p.prandtl_t), T(p.mu_inf), T(p.suth), T(p.beta),
          T(p.entropy_fix), T(p.k_inf), T(p.om_inf), p.incompressible, p.sst_vorticity, p.limiter, T(p.a1),
          p.flux, p.sa, T(p.qcr), T(p.mach)};
}
template <class T> CaseIn<T> cast(CaseIn<double> c) {
  return {cast<T>(c.L), cast<T>(c.R), cast<T>(c.g), cast<T>(c.n), T(c.area), T(c.mu), T(c.mut), T(c.d), cast<T>(c.P)};
}
