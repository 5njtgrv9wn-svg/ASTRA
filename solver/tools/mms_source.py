#!/usr/bin/python3
"""Manufactured solution for the mean flow (see mms.md).

  mms_source.py            write ../verify/mms_generated.h
  mms_source.py --check    compare the source terms with finite differences, and the C++ header with Python

Derivatives are exact: forward-mode dual numbers, nested once for the second derivatives in the viscous
terms. The formulas exist twice, here and in the C++ text below, and the check compares the two.
"""
import math, os, subprocess, sys, tempfile

# Amplitudes and wave numbers; shared by the Python formulas and the generated header.
C = {"A": 1.1, "B": 0.9, "D": 1.3,                      # wave numbers in x, y, z
     "RHO0": 1.0, "RHO1": 0.10, "DP1": 0.10,            # DP1 is a fraction of rho_inf * a_inf^2 / gamma
     "U0": 0.50, "U1": 0.08, "V0": 0.10, "V1": 0.06, "W0": 0.15, "W1": 0.07,
     "IU0": 1.0, "IU1": 0.20, "IV0": 0.20, "IV1": 0.12, "IW0": 0.15, "IP1": 0.15}


class Dual:
    """value and gradient in x, y, z; the entries may be Dual themselves"""
    __slots__ = ("v", "d")
    def __init__(self, v, d):
        self.v, self.d = v, d

    @staticmethod
    def of(a):
        return a if isinstance(a, Dual) else Dual(a, (0.0, 0.0, 0.0))

    def __add__(a, b):
        b = Dual.of(b)
        return Dual(a.v + b.v, tuple(p + q for p, q in zip(a.d, b.d)))
    __radd__ = __add__
    def __neg__(a):
        return Dual(-a.v, tuple(-p for p in a.d))
    def __sub__(a, b):
        return a + (-Dual.of(b))
    def __rsub__(a, b):
        return (-a) + b
    def __mul__(a, b):
        b = Dual.of(b)
        return Dual(a.v * b.v, tuple(p * b.v + a.v * q for p, q in zip(a.d, b.d)))
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = Dual.of(b)
        r = a.v / b.v
        return Dual(r, tuple((p - r * q) / b.v for p, q in zip(a.d, b.d)))
    def __rtruediv__(a, b):
        return Dual.of(b) / a


def sin(a):
    return Dual(sin(a.v), tuple(p * cos(a.v) for p in a.d)) if isinstance(a, Dual) else math.sin(a)
def cos(a):
    return Dual(cos(a.v), tuple(-(p * sin(a.v)) for p in a.d)) if isinstance(a, Dual) else math.cos(a)
def sqrt(a):
    if isinstance(a, Dual):
        r = sqrt(a.v)
        return Dual(r, tuple(p / (2.0 * r) for p in a.d))
    return math.sqrt(a)


def state(x, y, z, p, two_d):
    """rho, u, v, w, dp for floats or duals"""
    a, b, c = C["A"], C["B"], C["D"]
    if two_d:
        y = 0.0 * y
    if p["incompressible"]:
        V0, V1 = (0.0, 0.0) if two_d else (C["IV0"], C["IV1"])
        u = C["IU0"] + C["IU1"] * sin(a * x + 0.3) * cos(b * y) * cos(c * z + 0.2)
        v = V0 + V1 * cos(a * x + 0.3) * sin(b * y) * cos(c * z + 0.2)
        # chosen so that du/dx + dv/dy + dw/dz = 0
        w = C["IW0"] - (a * C["IU1"] + b * V1) / c * cos(a * x + 0.3) * cos(b * y) * sin(c * z + 0.2)
        return 1.0 + 0.0 * x, u, v, w, C["IP1"] * cos(a * x + 0.1) * cos(b * y + 0.4) * sin(c * z + 0.5)
    V0, V1 = (0.0, 0.0) if two_d else (C["V0"], C["V1"])
    rho = C["RHO0"] + C["RHO1"] * sin(a * x + 0.4) * cos(b * y + 0.2) * cos(c * z + 0.1)
    u = C["U0"] + C["U1"] * sin(a * x + 0.2) * cos(b * y + 0.3) * sin(c * z + 0.6)
    v = V0 + V1 * cos(a * x + 0.5) * sin(b * y + 0.4) * cos(c * z + 0.3)
    w = C["W0"] + C["W1"] * cos(a * x + 0.1) * cos(b * y + 0.5) * sin(c * z + 0.2)
    return rho, u, v, w, C["DP1"] / p["gamma"] * cos(a * x + 0.3) * sin(b * y + 0.7) * cos(c * z + 0.4)


def fluxes(q, g, p):
    """q = state, g[n] = gradient of (u, v, w, T). Returns [Fx, Fy, Fz], each (mass, mx, my, mz, energy),
    inviscid minus viscous."""
    rho, u, v, w, dp = q
    vel = (u, v, w)
    div = g[0][0] + g[1][1] + g[2][2]
    if p["incompressible"]:
        mu = p["mu_inf"]
    else:
        T = p["gamma"] * (dp + p["p_inf"]) / rho
        mu = p["mu_inf"] * T * sqrt(T) * (1.0 + p["suth"]) / (T + p["suth"])
    out = []
    for n in range(3):
        un = vel[n]
        tau = [mu * (g[m][n] + g[n][m]) for m in range(3)]
        tau[n] = tau[n] - 2.0 / 3.0 * mu * div
        f = [rho * un * vel[m] - tau[m] for m in range(3)]
        f[n] = f[n] + dp
        if p["incompressible"]:
            out.append([p["beta"] * un] + f + [0.0 * un])
        else:
            H = p["gamma"] / (p["gamma"] - 1.0) * (dp + p["p_inf"]) + 0.5 * rho * (u * u + v * v + w * w)
            heat = mu / (p["prandtl"] * (p["gamma"] - 1.0)) * g[3][n]
            out.append([rho * un] + f + [un * H - (tau[0] * u + tau[1] * v + tau[2] * w) - heat])
    return out


def temperature(q, p):
    return 0.0 * q[0] if p["incompressible"] else p["gamma"] * (q[4] + p["p_inf"]) / q[0]


def source(x, y, z, p, two_d):
    """exact divergence of the fluxes"""
    e = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    X = [Dual(Dual(c, e[n]), tuple(Dual.of(t) for t in e[n])) for n, c in enumerate((x, y, z))]
    q = state(X[0], X[1], X[2], p, two_d)
    s = [q[1], q[2], q[3], temperature(q, p)]
    f = fluxes([Dual.of(t).v for t in q], [[Dual.of(t).d[n] for n in range(3)] for t in s], p)
    return [f[0][m].d[0] + f[1][m].d[1] + f[2][m].d[2] for m in range(5)]


def source_fd(x, y, z, p, two_d, h=4e-3):
    """same, by 6th-order central differences of plain float values only"""
    W = ((1, 0.75), (2, -0.15), (3, 1 / 60))
    def diff(f, at, n):
        r = None
        for s, w in W:
            up, dn = list(at), list(at)
            up[n] += s * h
            dn[n] -= s * h
            d = [(a - b) * w / h for a, b in zip(f(*up), f(*dn))]
            r = d if r is None else [a + b for a, b in zip(r, d)]
        return r
    def scalars(*c):
        q = state(*c, p, two_d)
        return q[1], q[2], q[3], temperature(q, p)
    def flux(n):
        def f(*c):
            g = [diff(scalars, c, m) for m in range(3)]
            return fluxes(state(*c, p, two_d), [[g[m][s] for m in range(3)] for s in range(4)], p)[n]
        return f
    d = [diff(flux(n), (x, y, z), n) for n in range(3)]
    return [sum(d[n][m] for n in range(3)) for m in range(5)]


HEADER = r'''// Written by solver/tools/mms_source.py. Do not edit; see solver/tools/mms.md.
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

@CONSTANTS@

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
'''


def header():
    text = "constexpr double " + ",\n                 ".join("%s = %r" % kv for kv in C.items()) + ";"
    return HEADER.replace("@CONSTANTS@", text)


HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = os.path.join(HERE, "..", "verify", "mms_generated.h")
CASES = [(inc, two) for inc in (0, 1) for two in (0, 1)]
POINTS = [(0.13, 0.57, 0.31), (0.92, 0.08, 0.77), (0.5, 0.5, 0.5)]


def params(inc):
    return {"gamma": 1.4, "p_inf": 0.0 if inc else 1 / 1.4, "prandtl": 0.72, "mu_inf": 0.05, "suth": 0.368,
            "beta": 3.0, "incompressible": inc}


CPP = r"""#include <cstdio>
#include <initializer_list>
#include "@HEADER@"
static void show(double x, double y, double z, int inc, int two) {
  Params<double> p{};
  p.gamma = 1.4; p.p_inf = inc ? 0 : 1 / 1.4; p.prandtl = 0.72; p.mu_inf = 0.05; p.suth = 0.368;
  p.beta = 3; p.incompressible = inc;
  auto q = mms_state<double>(x, y, z, p, two);
  auto s = mms_source<double>(x, y, z, p, two);
  auto g = mms_grad<double>(x, y, z, p, two);
  printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g", q.rho, q.u, q.v, q.w, q.dp, s.c0, s.mx, s.my, s.mz, s.e);
  for (auto v : {g.u, g.v, g.w, g.t}) printf(" %.17g %.17g %.17g", v.x, v.y, v.z);
  printf("\n");
}
int main() {
  Params<float> f{};
  f.gamma = 1.4f; f.p_inf = 0.7f; f.prandtl = 0.72f;
  (void)mms_source<float>(0.f, 0.f, 0.f, f, false);   // must compile in single precision too
@LINES@
}
"""


def check(folder):
    """Returns (largest error against finite differences, largest difference between C++ and Python)."""
    worst, rows, lines = 0.0, [], []
    for inc, two in CASES:
        p = params(inc)
        for at in POINTS:
            s, f = source(*at, p, two), source_fd(*at, p, two)
            worst = max(worst, max(abs(a - b) for a, b in zip(s, f)))
            X = [Dual(c, tuple(float(m == n) for m in range(3))) for n, c in enumerate(at)]
            q = state(*X, p, two)
            grads = [g for t in (q[1], q[2], q[3], temperature(q, p)) for g in Dual.of(t).d]
            rows.append(list(state(*at, p, two)) + s + grads)
            lines.append("  show(%r, %r, %r, %d, %d);" % (at + (inc, two)))
    src, exe = os.path.join(folder, "mms_check.cpp"), os.path.join(folder, "mms_check")
    with open(src, "w") as f:
        f.write(CPP.replace("@HEADER@", os.path.abspath(TARGET)).replace("@LINES@", "\n".join(lines)))
    subprocess.run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror", src, "-o", exe], check=True)
    out = subprocess.run([exe], check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout
    got = [[float(t) for t in l.split()] for l in out.splitlines()]
    assert len(got) == len(rows) and all(len(g) == len(r) for g, r in zip(got, rows))
    return worst, max(abs(a - b) for g, r in zip(got, rows) for a, b in zip(g, r))


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        with open(TARGET) as f:
            if f.read() != header():
                raise SystemExit("mms_generated.h is not what this script writes; run it without arguments")
        with tempfile.TemporaryDirectory() as t:
            fd, cpp = check(t)
        print("exact against finite differences: %.2e   C++ against Python: %.2e" % (fd, cpp))
        sys.exit(0 if fd < 1e-8 and cpp < 1e-13 else 1)
    with open(TARGET, "w") as f:
        f.write(header())
    print("wrote", os.path.normpath(TARGET))
