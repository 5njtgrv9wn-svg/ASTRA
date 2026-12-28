// Spalart-Allmaras model, the "standard" form of NASA's Turbulence Modeling Resource (page "spalart"), with ft2 and with
// limiting method (c) for S-tilde (Allmaras, Johnson, Spalart, ICCFD7-1902). Results are given in the structs of sst.h, so
// the loops are shared: nu-tilde sits in the place of k, and the omega equation carries a constant.
//
// The transport equation is that of nu-tilde itself (not of rho nu-tilde), multiplied by the density of the cell:
//   rho D(nut)/Dt = rho [ cb1 (1-ft2) St nut - (cw1 fw - cb1/kappa^2 ft2) (nut/d)^2 + cb2/sigma |grad nut|^2 ]
//                 + rho/sigma div((nu + nut) grad nut)
// sa_diffusive_flux gives the last term without the density; the loops multiply by it.
#pragma once
#include "sst.h"

template <class T> CFD_FN T sa_diffusion(T nu, T nut) { return T(1.5) * (nu + cfd_max(nut, T(0))); }

// mut at the wall ghost is minus the interior value as in SST; sigk, sigw are not used by the SA loops.
template <class T> CFD_FN SstPoint<T> sa_point(Prim<T> q, T mu, Params<T> P) {
  T rho = P.incompressible ? T(1) : q.rho;
  T nut = cfd_max(q.k, T(0)), chi = nut * rho / mu, c3 = chi * chi * chi;
  SstPoint<T> s;
  s.F1 = T(0); s.F2 = T(0); s.sigk = T(0); s.sigw = T(0); s.beta = T(0); s.gamma = T(0); s.cross = T(0);
  s.mut = rho * nut * (c3 / (c3 + T(357.911)));              // cv1^3, cv1 = 7.1
  return s;
}

template <class T> CFD_FN SstSource<T> sa_source(Prim<T> q, Grad<T> g, T mu, T d, Params<T> P) {
  const T cb1 = T(0.1355), k2 = T(0.1681), cw1 = cb1 / k2 + T(1.5) * T(1.622), cw2 = T(0.3), cw36 = T(64);
  T rho = P.incompressible ? T(1) : q.rho;
  T nut = cfd_max(q.k, T(0)), chi = nut * rho / mu, c3 = chi * chi * chi, fv1 = c3 / (c3 + T(357.911));
  T fv2 = T(1) - chi / (T(1) + chi * fv1), id2 = T(1) / (d * d);
  T Om = cfd_sqrt(vorticity2(g)), sb = nut * id2 / k2 * fv2, st;
  if (sb >= T(-0.7) * Om) st = Om + sb;
  else st = Om + Om * (T(0.49) * Om + T(0.9) * sb) / (T(-0.5) * Om - sb);
  T x = nut * id2 / k2, r = x < T(10) * st ? x / st : T(10), r2 = r * r;
  T gg = r + cw2 * (r2 * r2 * r2 - r), g2 = gg * gg;
  // fw = [(1 + cw3^6) / (1 + cw3^6/g^6)]^(1/6), written so that neither end overflows
  T fw = gg > T(1e-3) ? cfd_pow(T(65) / (T(1) + cw36 / (g2 * g2 * g2)), T(1) / T(6)) : gg * T(1.0025874);
  T ft2 = T(1.2) * cfd_pow(T(2.718281828459045), T(-0.5) * cfd_min(chi * chi, T(100)));
  T n2 = g.k.x * g.k.x + g.k.y * g.k.y + g.k.z * g.k.z;
  T dest = cw1 * fw * nut * id2;                             // destruction / (rho nut)
  SstSource<T> s;
  s.sk = rho * ((cb1 * (T(1) - ft2) * st + cb1 / k2 * ft2 * nut * id2 - dest) * nut + T(1.5) * T(0.622) * n2);
  s.som = T(0);
  s.dk = rho * T(2) * dest;
  s.dom = T(0);
  return s;
}

// Diffusive fluxes of both turbulence values, for either model. nuk: nu-tilde at the face (SA).
template <class T>
CFD_FN Turb2<T> turb_diffusive_flux(Grad<T> g, Vec3<T> n, T area, Prim<T> q, T mu, T mut, T sigk, T sigw, Params<T> P) {
  if (P.sa) {
    Turb2<T> f;
    f.k = sa_diffusion(mu / (P.incompressible ? T(1) : q.rho), q.k) * area * dot3(g.k.x, g.k.y, g.k.z, n);
    f.om = T(0);
    return f;
  }
  return sst_diffusive_flux(g, n, area, mu, mut, sigk, sigw);
}
template <class T> CFD_FN SstPoint<T> turb_point(Prim<T> q, Grad<T> g, T mu, T d, Params<T> P) {
  if (P.sa) return sa_point(q, mu, P);
  return sst_point(q, g, mu, d, P);
}
template <class T> CFD_FN SstSource<T> turb_source(SstPoint<T> s, Prim<T> q, Grad<T> g, T mu, T d, Params<T> P) {
  if (P.sa) return sa_source(q, g, mu, d, P);
  return sst_source(s, q, g, P);
}
