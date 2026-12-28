// Other upwind fluxes for the compressible set, beside roe_flux of flux.h, and the choice between them.
// The implicit matrices stay those of Roe's scheme for all of them: that changes the way to the steady state, not the state.
#pragma once
#include "flux.h"

// HLLC (Toro, Spruce, Speares 1994) with the wave speeds of Batten et al. 1997. Keeps contacts and shear layers sharp;
// needs no entropy fix.
template <class T> CFD_FN Flux5<T> hllc_flux(Prim<T> L, Prim<T> R, Vec3<T> n, T area, Params<T> P) {
  T ul = dot3(L.u, L.v, L.w, n), ur = dot3(R.u, R.v, R.w, n);
  T cl = cfd_sqrt(P.gamma * (P.p_inf + L.dp) / L.rho), cr = cfd_sqrt(P.gamma * (P.p_inf + R.dp) / R.rho);
  RoeAvg<T> a = roe_average(L, R, n, P);
  T sl = cfd_min(ul - cl, a.un - a.c), sr = cfd_max(ur + cr, a.un + a.c);
  if (sl >= T(0)) return physical_flux(L, n, area, P);
  if (sr <= T(0)) return physical_flux(R, n, area, P);
  T ml = L.rho * (sl - ul), mr = R.rho * (sr - ur);          // ml < 0 < mr
  T sm = (R.dp - L.dp + ml * ul - mr * ur) / (ml - mr);      // speed of the contact
  bool left = sm >= T(0);
  Prim<T> q = left ? L : R;
  T s = left ? sl : sr, un = left ? ul : ur, m = left ? ml : mr;
  T d = sm - un, dps = q.dp + m * d;                         // pressure between the waves, minus p_inf
  T mass = m / (s - sm) * sm, p = P.p_inf + q.dp;
  T e = p / ((P.gamma - T(1)) * q.rho) + T(0.5) * (q.u * q.u + q.v * q.v + q.w * q.w) + d * (sm + p / m);
  Flux5<T> f;
  f.c0 = mass * area;
  f.mx = (mass * (q.u + d * n.x) + dps * n.x) * area;
  f.my = (mass * (q.v + d * n.y) + dps * n.y) * area;
  f.mz = (mass * (q.w + d * n.z) + dps * n.z) * area;
  f.e = (mass * e + sm * (P.p_inf + dps)) * area;
  return f;
}

// Split Mach number (fourth degree, beta = 1/8) and pressure (fifth degree) of AUSM+; the minus parts follow by
// M-(m) = -M+(-m) and P-(m) = 1 - P+(m).
template <class T> CFD_FN T ausm_mach(T m) {
  if (m >= T(1)) return m;
  if (m <= T(-1)) return T(0);
  T p = T(0.25) * (m + T(1)) * (m + T(1)), q = T(0.25) * (m - T(1)) * (m - T(1));
  return p * (T(1) + T(2) * q);
}
template <class T> CFD_FN T ausm_pressure(T m, T alpha) {
  if (m >= T(1)) return T(1);
  if (m <= T(-1)) return T(0);
  T p = T(0.25) * (m + T(1)) * (m + T(1)), q = T(0.25) * (m - T(1)) * (m - T(1));
  return p * ((T(2) - m) + T(16) * alpha * m * q);
}
// AUSM+-up (Liou, J. Comput. Phys. 214, 2006), Kp = 0.25, Ku = 0.75, sigma = 1.
template <class T> CFD_FN Flux5<T> ausm_flux(Prim<T> L, Prim<T> R, Vec3<T> n, T area, Params<T> P) {
  T ul = dot3(L.u, L.v, L.w, n), ur = dot3(R.u, R.v, R.w, n), g1 = P.gamma - T(1);
  T hl = P.gamma / g1 * (P.p_inf + L.dp) / L.rho + T(0.5) * (L.u * L.u + L.v * L.v + L.w * L.w);
  T hr = P.gamma / g1 * (P.p_inf + R.dp) / R.rho + T(0.5) * (R.u * R.u + R.v * R.v + R.w * R.w);
  T c2 = T(2) * g1 / (P.gamma + T(1));
  T al = cfd_sqrt(c2 * hl), ar = cfd_sqrt(c2 * hr);          // critical speeds of sound
  al = al * al / cfd_max(al, ul);
  ar = ar * ar / cfd_max(ar, -ur);
  T a = cfd_min(al, ar), ml = ul / a, mr = ur / a, mb = T(0.5) * (ml * ml + mr * mr);
  T mo = cfd_sqrt(cfd_min(T(1), cfd_max(mb, P.mach * P.mach))), fa = mo * (T(2) - mo);
  T rho = T(0.5) * (L.rho + R.rho), alpha = T(3) / T(16) * (T(-4) + T(5) * fa * fa);
  T m = ausm_mach(ml) - ausm_mach(-mr) - T(0.25) / fa * cfd_max(T(1) - mb, T(0)) * (R.dp - L.dp) / (rho * a * a);
  T pl = ausm_pressure(ml, alpha), pr = ausm_pressure(mr, alpha);   // pr: plus part of the right state
  T dps = pl * L.dp + (T(1) - pr) * R.dp + (pl - pr) * P.p_inf
        - T(0.75) * pl * (T(1) - pr) * T(2) * rho * fa * a * (ur - ul);
  bool left = m > T(0);
  Prim<T> q = left ? L : R;
  T mass = a * m * q.rho * area, pa = dps * area;
  Flux5<T> f;
  f.c0 = mass;
  f.mx = mass * q.u + pa * n.x;
  f.my = mass * q.v + pa * n.y;
  f.mz = mass * q.w + pa * n.z;
  f.e = mass * (left ? hl : hr);
  return f;
}

template <class T> CFD_FN Flux5<T> upwind_flux(Prim<T> L, Prim<T> R, Vec3<T> n, T area, Params<T> P) {
  if (P.flux == CFD_FLUX_HLLC) return hllc_flux(L, R, n, area, P);
  if (P.flux == CFD_FLUX_AUSM) return ausm_flux(L, R, n, area, P);
  return roe_flux(L, R, n, area, P);
}
