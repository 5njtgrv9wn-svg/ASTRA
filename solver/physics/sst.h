// Menter SST, NASA "SSTm" form (PLAN.md section 4.2); P.sst_vorticity = 1 gives SST-Vm.
// Both equation sets; incompressible uses rho = 1.
#pragma once
#include "types.h"
#include "flux.h"

template <class T> struct SstPoint { T F1, F2, mut, sigk, sigw, beta, gamma, cross; };
// sk, som: net source per volume (production - destruction, + cross diffusion for omega).
// dk, dom: minus the derivative of the sink terms by k and by omega (not by rho k), >= 0.
template <class T> struct SstSource { T sk, som, dk, dom; };
template <class T> struct Turb2 { T k, om; };

template <class T> CFD_FN T vorticity2(Grad<T> g) {
  T x = g.w.y - g.v.z, y = g.u.z - g.w.x, z = g.v.x - g.u.y;
  return x * x + y * y + z * z;
}
// S^2 = 2 Sij Sij
template <class T> CFD_FN T strain2(Grad<T> g) {
  T xy = g.u.y + g.v.x, xz = g.u.z + g.w.x, yz = g.v.z + g.w.y;
  return T(2) * (g.u.x * g.u.x + g.v.y * g.v.y + g.w.z * g.w.z) + xy * xy + xz * xz + yz * yz;
}

// tanh for x >= 0 with small relative error near 0. Metal's tanh is only accurate to about
// 1e-8 absolute, which showed up as 1% errors in mut where F2 is about 1e-6 and Omega is large.
template <class T> CFD_FN T sst_tanh(T x) {
  if (x >= T(0.1)) return cfd_tanh(x);
  T y = x * x;
  T p = T(21844) / T(6081075);
  p = T(-1382) / T(155925) + y * p;
  p = T(62) / T(2835) + y * p;
  p = T(-17) / T(315) + y * p;
  p = T(2) / T(15) + y * p;
  p = T(-1) / T(3) + y * p;
  return x + x * y * p;
}

// cd_floor replaces the dimensional 1e-20 in CDkw: the floor is cd_floor * rho k / d^2.
// The third entry of arg1 is then at most 4 sigma_w2 / cd_floor. That is far above the value
// where tanh(arg1^4) equals 1, so any cd_floor below about 1 gives the same F1.
template <class T>
CFD_FN SstPoint<T> sst_point_floor(Prim<T> q, Grad<T> g, T mu, T d, Params<T> P, T cd_floor) {
  T bs = T(0.09), a1 = P.a1, sw2 = T(0.856);
  T rho = P.incompressible ? T(1) : q.rho;
  T k = cfd_max(q.k, T(0)), om = cfd_max(q.om, T(1e-12));
  T d2 = d * d;
  T ta = cfd_sqrt(k) / (bs * om * d);
  T tb = T(500) * (mu / rho) / (d2 * om);
  T dkdw = T(2) * rho * sw2 * (dot3(g.k.x, g.k.y, g.k.z, g.om) / om);
  T cd = dkdw * d2, rk = rho * k;
  T tc = cd > cd_floor * rk ? T(4) * sw2 * rk / cd : T(4) * sw2 / cd_floor;
  // Limits on arg1 and arg2 keep the powers finite and tanh away from large arguments,
  // where exp overflows. tanh is 1 to double precision at both limits.
  T g1 = cfd_min(cfd_min(cfd_max(ta, tb), tc), T(2.5));
  T g2 = cfd_min(cfd_max(T(2) * ta, tb), T(5));
  g1 = g1 * g1;
  SstPoint<T> s;
  // 1 - tanh(x) = 2/(1 + exp(2x)). It multiplies the cross diffusion, which can be much larger
  // than the other omega terms, so 1 - F1 needs a small relative error where F1 is nearly 1.
  T e = T(2) / (T(1) + cfd_pow(T(2.718281828459045), T(2) * g1 * g1));
  s.F1 = T(1) - e;
  s.F2 = sst_tanh(g2 * g2);
  s.mut = rho * a1 * k / cfd_max(a1 * om, cfd_sqrt(vorticity2(g)) * s.F2);
  T f = s.F1;
  s.sigk = f * T(0.85) + e * T(1);
  s.sigw = f * T(0.5) + e * sw2;
  s.beta = f * T(0.075) + e * T(0.0828);
  // gamma_i = beta_i/beta* - sigma_wi kappa^2/sqrt(beta*), kappa = 0.41, sqrt(beta*) = 0.3
  T kk = T(0.1681) / T(0.3);
  s.gamma = f * (T(0.075) / bs - T(0.5) * kk) + e * (T(0.0828) / bs - sw2 * kk);
  s.cross = e * dkdw;
  return s;
}
template <class T> CFD_FN SstPoint<T> sst_point(Prim<T> q, Grad<T> g, T mu, T d, Params<T> P) {
  return sst_point_floor(q, g, mu, d, P, T(1e-6));
}

template <class T> CFD_FN SstSource<T> sst_source(SstPoint<T> s, Prim<T> q, Grad<T> g, Params<T> P) {
  T bs = T(0.09);
  T rho = P.incompressible ? T(1) : q.rho;
  T k = cfd_max(q.k, T(0)), om = cfd_max(q.om, T(1e-12));
  T s2 = P.sst_vorticity ? vorticity2(g) : strain2(g);
  T destk = bs * rho * om * k;
  SstSource<T> r;
  r.sk = cfd_min(s.mut * s2, T(20) * destk) - destk;
  // (gamma/nu_t) P with P = mut s2: mut cancels, and the limiter does not apply here.
  r.som = s.gamma * rho * s2 - s.beta * rho * om * om + s.cross;
  r.dk = bs * rho * om;
  r.dom = T(2) * s.beta * rho * om + cfd_max(-s.cross, T(0)) / om;
  return r;
}

// Wall value; d1 = distance from the wall to the first cell centre.
template <class T> CFD_FN T omega_wall(T mu, T rho, T d1) {
  return T(60) * mu / (rho * T(0.075) * d1 * d1);
}

// First-order upwind. mdot: mass flux through the face from L to R, area included
// (use mass_flux() from flux.h, which removes beta in the incompressible case).
template <class T> CFD_FN Turb2<T> sst_advective_flux(T mdot, T kL, T omL, T kR, T omR) {
  T p = cfd_max(mdot, T(0)), m = cfd_min(mdot, T(0));
  Turb2<T> f;
  f.k = p * kL + m * kR;
  f.om = p * omL + m * omR;
  return f;
}

// Subtracted from the advective flux, like viscous_flux. sigk, sigw: face values.
template <class T>
CFD_FN Turb2<T> sst_diffusive_flux(Grad<T> g, Vec3<T> n, T area, T mu, T mut, T sigk, T sigw) {
  Turb2<T> f;
  f.k = (mu + sigk * mut) * area * dot3(g.k.x, g.k.y, g.k.z, n);
  f.om = (mu + sigw * mut) * area * dot3(g.om.x, g.om.y, g.om.z, n);
  return f;
}
