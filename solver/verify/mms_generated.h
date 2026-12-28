// Written by solver/tools/mms_source.py. Do not edit; see solver/tools/mms.md.
// Smooth manufactured solution of the laminar mean flow, both equation sets.
//   Prim<T>  mms_state <T>(x, y, z, params, two_d)   exact values at a point
//   Flux5<T> mms_source<T>(x, y, z, params, two_d)   divergence of (inviscid - viscous) flux at a point
//   Grad<T>  mms_grad  <T>(x, y, z, params, two_d)   exact gradients of u, v, w and temperature
// Use as: residual = sum of outward fluxes - source * volume. Use T = double.
// CPU only. The state carries k = params.k_inf and om = params.om_inf, but the source has no eddy
// viscosity: run with the turbulence model off (mu_t = 0).
#pragma once
#include <cmath>
#include "../physics/types.h"

namespace mms {
template <class T> struct Dual { T v, d[3]; };          // value and gradient; T may be Dual itself

inline double lift(double, double c) { return c; }      // constant c in the type of the first argument
inline float lift(float, double c) { return float(c); }
template <class T> Dual<T> lift(const Dual<T>& a, double c) {
  T z = lift(a.v, 0.0);
  return {lift(a.v, c), {z, z, z}};
}
template <class T> Dual<T> operator+(const Dual<T>& a, const Dual<T>& b) {
  return {a.v + b.v, {a.d[0] + b.d[0], a.d[1] + b.d[1], a.d[2] + b.d[2]}};
}
template <class T> Dual<T> operator-(const Dual<T>& a, const Dual<T>& b) {
  return {a.v - b.v, {a.d[0] - b.d[0], a.d[1] - b.d[1], a.d[2] - b.d[2]}};
}
template <class T> Dual<T> operator*(const Dual<T>& a, const Dual<T>& b) {
  return {a.v * b.v, {a.d[0] * b.v + a.v * b.d[0], a.d[1] * b.v + a.v * b.d[1], a.d[2] * b.v + a.v * b.d[2]}};
}
template <class T> Dual<T> operator/(const Dual<T>& a, const Dual<T>& b) {
  T r = a.v / b.v;
  return {r, {(a.d[0] - r * b.d[0]) / b.v, (a.d[1] - r * b.d[1]) / b.v, (a.d[2] - r * b.d[2]) / b.v}};
}
template <class T> Dual<T> operator*(double a, const Dual<T>& b) { return lift(b, a) * b; }

inline double sin_(double a) { return std::sin(a); }
inline double cos_(double a) { return std::cos(a); }
inline double sqrt_(double a) { return std::sqrt(a); }
inline float sin_(float a) { return std::sin(a); }
inline float cos_(float a) { return std::cos(a); }
inline float sqrt_(float a) { return std::sqrt(a); }
template <class T> Dual<T> sin_(const Dual<T>& a) {
  T c = cos_(a.v);
  return {sin_(a.v), {a.d[0] * c, a.d[1] * c, a.d[2] * c}};
}
template <class T> Dual<T> cos_(const Dual<T>& a) {
  T s = lift(a.v, 0.0) - sin_(a.v);
  return {cos_(a.v), {a.d[0] * s, a.d[1] * s, a.d[2] * s}};
}
template <class T> Dual<T> sqrt_(const Dual<T>& a) {
  T r = sqrt_(a.v), t = r + r;
  return {r, {a.d[0] / t, a.d[1] / t, a.d[2] / t}};
}

constexpr double A = 1.1,
                 B = 0.9,
                 D = 1.3,
                 RHO0 = 1.0,
                 RHO1 = 0.1,
                 DP1 = 0.1,
                 U0 = 0.5,
                 U1 = 0.08,
                 V0 = 0.1,
                 V1 = 0.06,
                 W0 = 0.15,
                 W1 = 0.07,
                 IU0 = 1.0,
                 IU1 = 0.2,
                 IV0 = 0.2,
                 IV1 = 0.12,
                 IW0 = 0.15,
                 IP1 = 0.15;

template <class S> struct State { S rho, u, v, w, dp; };

// S is T or a dual of any depth.
template <class S, class T> State<S> state(S x, S y, S z, const Params<T>& p, bool two_d) {
  if (two_d) y = lift(y, 0.0);
  auto num = [&](double c) { return lift(x, c); };
  auto ax = [&](double phase) { return num(A) * x + num(phase); };
  auto by = [&](double phase) { return num(B) * y + num(phase); };
  auto cz = [&](double phase) { return num(D) * z + num(phase); };
  if (p.incompressible) {
    const double v0 = two_d ? 0 : IV0, v1 = two_d ? 0 : IV1;
    const double w1 = (A * IU1 + B * v1) / D;            // makes the divergence zero
    return {num(1),
            num(IU0) + num(IU1) * sin_(ax(0.3)) * cos_(by(0)) * cos_(cz(0.2)),
            num(v0) + num(v1) * cos_(ax(0.3)) * sin_(by(0)) * cos_(cz(0.2)),
            num(IW0) - num(w1) * cos_(ax(0.3)) * cos_(by(0)) * sin_(cz(0.2)),
            num(IP1) * cos_(ax(0.1)) * cos_(by(0.4)) * sin_(cz(0.5))};
  }
  const double v0 = two_d ? 0 : V0, v1 = two_d ? 0 : V1;
  return {num(RHO0) + num(RHO1) * sin_(ax(0.4)) * cos_(by(0.2)) * cos_(cz(0.1)),
          num(U0) + num(U1) * sin_(ax(0.2)) * cos_(by(0.3)) * sin_(cz(0.6)),
          num(v0) + num(v1) * cos_(ax(0.5)) * sin_(by(0.4)) * cos_(cz(0.3)),
          num(W0) + num(W1) * cos_(ax(0.1)) * cos_(by(0.5)) * sin_(cz(0.2)),
          num(DP1 / double(p.gamma)) * cos_(ax(0.3)) * sin_(by(0.7)) * cos_(cz(0.4))};
}

template <class S, class T> S temperature(const State<S>& q, const Params<T>& p) {
  if (p.incompressible) return lift(q.rho, 0.0);
  return lift(q.rho, p.gamma) * (q.dp + lift(q.rho, p.p_inf)) / q.rho;
}

template <class T> Dual<T> seed(T x, int n) {
  Dual<T> r{x, {T(0), T(0), T(0)}};
  r.d[n] = T(1);
  return r;
}
}  // namespace mms

template <class T> Prim<T> mms_state(T x, T y, T z, Params<T> p, bool two_d) {
  auto q = mms::state<T, T>(x, y, z, p, two_d);
  return {q.rho, q.u, q.v, q.w, q.dp, p.k_inf, p.om_inf};
}

template <class T> Grad<T> mms_grad(T x, T y, T z, Params<T> p, bool two_d) {
  using namespace mms;
  auto q = state<Dual<T>, T>(seed(x, 0), seed(y, 1), seed(z, 2), p, two_d);
  auto t = temperature(q, p);
  auto g = [](const Dual<T>& a) { return Vec3<T>{a.d[0], a.d[1], a.d[2]}; };
  return {g(q.u), g(q.v), g(q.w), g(t), {T(0), T(0), T(0)}, {T(0), T(0), T(0)}};
}

template <class T> Flux5<T> mms_source(T x, T y, T z, Params<T> p, bool two_d) {
  using namespace mms;
  using D1 = Dual<T>;
  using D2 = Dual<D1>;
  auto var = [](T c, int n) {
    D1 zero{T(0), {T(0), T(0), T(0)}};
    D2 r{seed(c, n), {zero, zero, zero}};
    r.d[n].v = T(1);
    return r;
  };
  auto Q = state<D2, T>(var(x, 0), var(y, 1), var(z, 2), p, two_d);
  D2 S[4] = {Q.u, Q.v, Q.w, temperature(Q, p)};
  D1 rho = Q.rho.v, dp = Q.dp.v, vel[3] = {Q.u.v, Q.v.v, Q.w.v}, Te = S[3].v;
  D1 zero = lift(rho, 0.0), mu = lift(rho, p.mu_inf), H = zero;
  const double gam = double(p.gamma), suth = double(p.suth);
  if (!p.incompressible) {
    mu = mu * Te * sqrt_(Te) * lift(rho, 1.0 + suth) / (Te + lift(rho, suth));
    H = (gam / (gam - 1.0)) * (dp + lift(rho, p.p_inf))
      + 0.5 * rho * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
  }
  D1 div = S[0].d[0] + S[1].d[1] + S[2].d[2];
  T out[5] = {T(0), T(0), T(0), T(0), T(0)};
  for (int n = 0; n < 3; ++n) {
    D1 work = zero;
    for (int m = 0; m < 3; ++m) {
      D1 tau = mu * (S[m].d[n] + S[n].d[m]);
      if (m == n) tau = tau - (2.0 / 3.0) * mu * div;
      D1 f = rho * vel[n] * vel[m] - tau;
      if (m == n) f = f + dp;
      out[1 + m] += f.d[n];
      work = work + tau * vel[m];
    }
    if (p.incompressible) {
      out[0] += p.beta * vel[n].d[n];
    } else {
      D1 mass = rho * vel[n];
      D1 heat = (1.0 / (double(p.prandtl) * (gam - 1.0))) * mu * S[3].d[n];
      D1 e = vel[n] * H - work - heat;
      out[0] += mass.d[n];
      out[4] += e.d[n];
    }
  }
  return {out[0], out[1], out[2], out[3], out[4]};
}
