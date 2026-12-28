// Viscous flux of the mean flow. SSTm form: no (2/3) rho k in stress or energy.
// Sign: total face flux = convective flux - viscous flux.
#pragma once
#include "types.h"
#include "flux.h"

// g holds face gradients; g.t is the gradient of T = gamma p / rho.
// Incompressible: c0 = e = 0, and the div(u) part of the stress is left out.
template <class T>
CFD_FN Flux5<T> viscous_flux(Prim<T> qf, Grad<T> g, Vec3<T> n, T area, T mu, T mut, Params<T> P) {
  Flux5<T> f;
  T m = (mu + mut) * area;
  T div = P.incompressible ? T(0) : T(2) / T(3) * (g.u.x + g.v.y + g.w.z);
  T sxy = g.u.y + g.v.x, sxz = g.u.z + g.w.x, syz = g.v.z + g.w.y;
  f.c0 = T(0);
  f.mx = m * ((T(2) * g.u.x - div) * n.x + sxy * n.y + sxz * n.z);
  f.my = m * (sxy * n.x + (T(2) * g.v.y - div) * n.y + syz * n.z);
  f.mz = m * (sxz * n.x + syz * n.y + (T(2) * g.w.z - div) * n.z);
  if (P.qcr > T(0)) {
    // QCR2000: tau_ij - c (O_ik tau_jk + O_jk tau_ik) for the turbulent stress, O = 2 W / |grad u|.
    T e[3][3] = {{g.u.x, g.u.y, g.u.z}, {g.v.x, g.v.y, g.v.z}, {g.w.x, g.w.y, g.w.z}}, nv[3] = {n.x, n.y, n.z};
    T t[3][3] = {{T(2) * g.u.x - div, sxy, sxz}, {sxy, T(2) * g.v.y - div, syz}, {sxz, syz, T(2) * g.w.z - div}}, a[3], s2 = T(0);
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) s2 += e[i][j] * e[i][j];
    T c = P.qcr * mut * area / cfd_sqrt(cfd_max(s2, T(1e-20)));
    for (int i = 0; i < 3; i++) {
      a[i] = T(0);
      for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++)
        a[i] += ((e[i][k] - e[k][i]) * t[j][k] + (e[j][k] - e[k][j]) * t[i][k]) * nv[j];
    }
    f.mx -= c * a[0]; f.my -= c * a[1]; f.mz -= c * a[2];
  }
  f.e = T(0);
  if (!P.incompressible) {
    // Enthalpy = T/(gamma-1) in units of a_inf^2.
    T cond = (mu / P.prandtl + mut / P.prandtl_t) / (P.gamma - T(1));
    f.e = qf.u * f.mx + qf.v * f.my + qf.w * f.mz + cond * area * dot3(g.t.x, g.t.y, g.t.z, n);
  }
  return f;
}

// J with viscous_flux ~ J (qR - qL), n pointing from L to R, dist = distance between the
// cell centres along n. Keeps normal derivatives only; mu, mut and the velocity in the
// work term are frozen. Subtract like the flux: diagonals get +J on both sides.
// Incompressible: column 0 and row 4 are zero.
template <class T>
CFD_FN Mat5<T> viscous_jacobian_thin(Prim<T> q, T dist, Vec3<T> n, T area, T mu, T mut, Params<T> P) {
  Mat5<T> J = mat5_zero<T>();
  T vel[3] = {q.u, q.v, q.w};
  T nv[3] = {n.x, n.y, n.z};
  T m = (mu + mut) * area / dist;
  T cn = P.incompressible ? T(1) : T(1) / T(3);
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) J.a[i + 1][j + 1] = m * cn * nv[i] * nv[j];
    J.a[i + 1][i + 1] += m;
  }
  if (P.incompressible) return J;
  for (int j = 0; j < 3; j++)
    J.a[4][j + 1] = vel[0] * J.a[1][j + 1] + vel[1] * J.a[2][j + 1] + vel[2] * J.a[3][j + 1];
  T cond = (mu / P.prandtl + mut / P.prandtl_t) / (P.gamma - T(1)) * area / dist;
  J.a[4][0] = -cond * temperature(q, P) / q.rho;
  J.a[4][4] = cond * P.gamma / q.rho;
  return J;
}
