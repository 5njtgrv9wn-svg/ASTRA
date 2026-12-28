// Convective fluxes and their matrices.
//
// Slot order everywhere: columns rho,u,v,w,dp; rows c0,mx,my,mz,e.
// Every flux and matrix is already multiplied by the face area.
//
// Incompressible set: unknowns u,v,w,dp; equations c0 (dp/dtau + beta div u = 0),
// mx, my, mz. Column 0 (rho) and row 4 (e) are unused:
//   flux_jacobian, roe_abs_matrix, viscous_jacobian_thin: column 0 and row 4 are zero.
//   cons_from_prim: row 0 has its 1 in column 4 (c0 <-> dp) and row 4 has its 1 in
//   column 0, i.e. the trivial equation d(rho) = 0. So  V/dtau * cons_from_prim + ...
//   is regular for V/dtau > 0, and d(rho) = 0 comes out because the e residual is 0.
//   Its diagonal contains zeros, so it must be solved with pivoting (blocktri.h).
// Density is taken as exactly 1 there; q.rho is not read.
#pragma once
#include "types.h"
#include "blocktri.h"

template <class T> CFD_FN T dot3(T ax, T ay, T az, Vec3<T> n) { return ax * n.x + ay * n.y + az * n.z; }

// T = gamma p / rho, free stream = 1. Incompressible: 1.
template <class T> CFD_FN T temperature(Prim<T> q, Params<T> P) {
  if (P.incompressible) return T(1);
  return P.gamma * (P.p_inf + q.dp) / q.rho;
}

// Sutherland's law relative to mu_inf at T = 1.
template <class T> CFD_FN T viscosity(T temp, Params<T> P) {
  if (P.incompressible) return P.mu_inf;
  return P.mu_inf * temp * cfd_sqrt(temp) * (T(1) + P.suth) / (temp + P.suth);
}

template <class T> CFD_FN Flux5<T> physical_flux(Prim<T> q, Vec3<T> n, T area, Params<T> P) {
  Flux5<T> f;
  T un = dot3(q.u, q.v, q.w, n) * area;
  T pa = q.dp * area;
  if (P.incompressible) {
    f.c0 = P.beta * un;
    f.mx = un * q.u + pa * n.x;
    f.my = un * q.v + pa * n.y;
    f.mz = un * q.w + pa * n.z;
    f.e = T(0);
    return f;
  }
  T m = q.rho * un;
  T v2 = q.u * q.u + q.v * q.v + q.w * q.w;
  f.c0 = m;
  f.mx = m * q.u + pa * n.x;
  f.my = m * q.v + pa * n.y;
  f.mz = m * q.w + pa * n.z;
  f.e = P.gamma / (P.gamma - T(1)) * (P.p_inf + q.dp) * un + T(0.5) * m * v2;
  return f;
}

// Mass flux through the face for k and omega; the incompressible c0 carries a factor beta.
template <class T> CFD_FN T mass_flux(Flux5<T> f, Params<T> P) {
  return P.incompressible ? f.c0 / P.beta : f.c0;
}

template <class T> CFD_FN T spectral_radius(Prim<T> q, Vec3<T> n, T area, Params<T> P) {
  T un = dot3(q.u, q.v, q.w, n);
  T c = P.incompressible ? cfd_sqrt(un * un + P.beta)
                         : cfd_sqrt(P.gamma * (P.p_inf + q.dp) / q.rho);
  return (cfd_abs(un) + c) * area;
}

// Harten's fix: |lam| rounded off below delta.
template <class T> CFD_FN T fixed_abs(T lam, T delta) {
  T l = cfd_abs(lam);
  return l < delta ? T(0.5) * (l * l / delta + delta) : l;
}

// Averaged state and absolute wave speeds of a face.
// l0: entropy and shear waves, lm: un - c, lp: un + c.
// The entropy fix acts on lm and lp only. On l0 it would smear stationary contacts and
// boundary layers, where un is almost zero.
template <class T> struct RoeAvg { T rho, u, v, w, un, h, c, l0, lm, lp; };

template <class T> CFD_FN RoeAvg<T> roe_average(Prim<T> L, Prim<T> R, Vec3<T> n, Params<T> P) {
  RoeAvg<T> a;
  if (P.incompressible) {
    // Plain mean satisfies the Roe property F(R)-F(L) = A (R-L) for this system.
    a.rho = T(1);
    a.u = T(0.5) * (L.u + R.u);
    a.v = T(0.5) * (L.v + R.v);
    a.w = T(0.5) * (L.w + R.w);
    a.un = dot3(a.u, a.v, a.w, n);
    a.h = T(0);
    a.c = cfd_sqrt(a.un * a.un + P.beta);
  } else {
    T sl = cfd_sqrt(L.rho), sr = cfd_sqrt(R.rho);
    T inv = T(1) / (sl + sr);
    T wl = sl * inv, wr = sr * inv;
    a.rho = sl * sr;
    a.u = wl * L.u + wr * R.u;
    a.v = wl * L.v + wr * R.v;
    a.w = wl * L.w + wr * R.w;
    a.un = dot3(a.u, a.v, a.w, n);
    // Same value as (gamma-1)(H - V^2/2), but a sum of positive terms.
    T du = R.u - L.u, dv = R.v - L.v, dw = R.w - L.w;
    T gm1 = P.gamma - T(1);
    T c2 = P.gamma * (wl * ((P.p_inf + L.dp) / L.rho) + wr * ((P.p_inf + R.dp) / R.rho))
         + T(0.5) * gm1 * wl * wr * (du * du + dv * dv + dw * dw);
    a.c = cfd_sqrt(c2);
    a.h = c2 / gm1 + T(0.5) * (a.u * a.u + a.v * a.v + a.w * a.w);
  }
  T delta = P.entropy_fix * (cfd_abs(a.un) + a.c);
  a.l0 = cfd_abs(a.un);
  a.lm = fixed_abs(a.un - a.c, delta);
  a.lp = fixed_abs(a.un + a.c, delta);
  return a;
}

// |A| (R - L) per unit area.
template <class T> CFD_FN Flux5<T> roe_dissipation(RoeAvg<T> a, Prim<T> L, Prim<T> R, Vec3<T> n, Params<T> P) {
  Flux5<T> d;
  T du = R.u - L.u, dv = R.v - L.v, dw = R.w - L.w, dp = R.dp - L.dp;
  T dun = dot3(du, dv, dw, n);
  if (P.incompressible) {
    // Eigenvectors in (dp, velocity): (beta, +-(beta n + lam V)/c) for lam = un +- c,
    // and (0, any tangent) for lam = un. un +- c never vanish because c > |un|.
    T sp = a.un + a.c, sm = a.un - a.c, ic = T(1) / a.c;
    T ap = T(0.5) * ic * (dun - sm * dp / P.beta);
    T am = T(0.5) * ic * (sp * dp / P.beta - dun);
    T bp = (a.lp - a.l0) * ap * ic, bm = -(a.lm - a.l0) * am * ic;
    T nn = P.beta * (bp + bm), vv = bp * sp + bm * sm;
    d.c0 = P.beta * (a.lp * ap + a.lm * am);
    d.mx = nn * n.x + vv * a.u + a.l0 * du;
    d.my = nn * n.y + vv * a.v + a.l0 * dv;
    d.mz = nn * n.z + vv * a.w + a.l0 * dw;
    d.e = T(0);
    return d;
  }
  T ic2 = T(1) / (a.c * a.c);
  T am = a.lm * T(0.5) * ic2 * (dp - a.rho * a.c * dun);
  T ap = a.lp * T(0.5) * ic2 * (dp + a.rho * a.c * dun);
  T a0 = a.l0 * ((R.rho - L.rho) - dp * ic2);
  T sh = a.l0 * a.rho;
  T s = am + ap + a0, dc = (ap - am) * a.c;
  T nn = dc - sh * dun;
  d.c0 = s;
  d.mx = s * a.u + nn * n.x + sh * du;
  d.my = s * a.v + nn * n.y + sh * dv;
  d.mz = s * a.w + nn * n.z + sh * dw;
  d.e = (am + ap) * a.h + a0 * T(0.5) * (a.u * a.u + a.v * a.v + a.w * a.w)
      + nn * a.un + sh * (a.u * du + a.v * dv + a.w * dw);
  return d;
}

// First-order or reconstructed states in; n points from L to R.
template <class T> CFD_FN Flux5<T> roe_flux(Prim<T> L, Prim<T> R, Vec3<T> n, T area, Params<T> P) {
  Flux5<T> fl = physical_flux(L, n, area, P);
  Flux5<T> fr = physical_flux(R, n, area, P);
  Flux5<T> d = roe_dissipation(roe_average(L, R, n, P), L, R, n, P);
  T h = T(0.5), ha = T(0.5) * area;
  fl.c0 = h * (fl.c0 + fr.c0) - ha * d.c0;
  fl.mx = h * (fl.mx + fr.mx) - ha * d.mx;
  fl.my = h * (fl.my + fr.my) - ha * d.my;
  fl.mz = h * (fl.mz + fr.mz) - ha * d.mz;
  fl.e = h * (fl.e + fr.e) - ha * d.e;
  return fl;
}

// d(flux)/d(rho,u,v,w,dp). Incompressible: column 0 and row 4 are zero.
template <class T> CFD_FN Mat5<T> flux_jacobian(Prim<T> q, Vec3<T> n, T area, Params<T> P) {
  Mat5<T> J = mat5_zero<T>();
  T vel[3] = {q.u, q.v, q.w};
  T na[3] = {n.x * area, n.y * area, n.z * area};
  T un = dot3(q.u, q.v, q.w, n) * area;
  T rho = P.incompressible ? T(1) : q.rho;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) J.a[i + 1][j + 1] = rho * vel[i] * na[j];
    J.a[i + 1][i + 1] += rho * un;
    J.a[i + 1][4] = na[i];
  }
  if (P.incompressible) {
    for (int j = 0; j < 3; j++) J.a[0][j + 1] = P.beta * na[j];
    return J;
  }
  T g = P.gamma / (P.gamma - T(1));
  T ek = T(0.5) * (q.u * q.u + q.v * q.v + q.w * q.w);
  T rh = g * (P.p_inf + q.dp) + q.rho * ek;
  J.a[0][0] = un;
  J.a[4][0] = ek * un;
  J.a[4][4] = g * un;
  for (int j = 0; j < 3; j++) {
    J.a[0][j + 1] = q.rho * na[j];
    J.a[j + 1][0] = vel[j] * un;
    J.a[4][j + 1] = rh * na[j] + q.rho * un * vel[j];
  }
  return J;
}

// M with roe_flux = 0.5 (FL + FR) - 0.5 M (R - L), differences in rho,u,v,w,dp.
// M = |A| * cons_from_prim at the Roe state, so the eigenvalues |lambda| belong to
// M * inverse(cons_from_prim), not to M itself.
// Incompressible: column 0 and row 4 are zero.
template <class T> CFD_FN Mat5<T> roe_abs_matrix(Prim<T> L, Prim<T> R, Vec3<T> n, T area, Params<T> P) {
  Mat5<T> M = mat5_zero<T>();
  RoeAvg<T> a = roe_average(L, R, n, P);
  T vel[3] = {a.u, a.v, a.w};
  T nv[3] = {n.x, n.y, n.z};
  T l0 = a.l0 * area, lm = a.lm * area, lp = a.lp * area;
  if (P.incompressible) {
    T sp = a.un + a.c, sm = a.un - a.c, ic = T(1) / a.c, ib = T(1) / P.beta;
    // ap = apu*dun + app*dp, am = -apu*dun + amp*dp
    T apu = T(0.5) * ic, app = -T(0.5) * ic * sm * ib, amp = T(0.5) * ic * sp * ib;
    T kp = (lp - l0) * ic, km = -(lm - l0) * ic;
    T nu = P.beta * (kp - km) * apu, vu = (kp * sp - km * sm) * apu;
    T np = P.beta * (kp * app + km * amp), vp = kp * sp * app + km * sm * amp;
    M.a[0][4] = P.beta * (lp * app + lm * amp);
    for (int i = 0; i < 3; i++) {
      M.a[0][i + 1] = P.beta * (lp - lm) * apu * nv[i];
      M.a[i + 1][4] = np * nv[i] + vp * vel[i];
      for (int j = 0; j < 3; j++) M.a[i + 1][j + 1] = (nu * nv[i] + vu * vel[i]) * nv[j];
      M.a[i + 1][i + 1] += l0;
    }
    return M;
  }
  T ek = T(0.5) * (a.u * a.u + a.v * a.v + a.w * a.w);
  T ic2 = T(1) / (a.c * a.c);
  T sum = T(0.5) * (lp + lm), dif = T(0.5) * (lp - lm);
  T r0 = l0 * a.rho;
  // Column rho: entropy wave only.
  M.a[0][0] = l0;
  M.a[4][0] = l0 * ek;
  // Column dp.
  T sp = (sum - l0) * ic2, np = dif / a.c;
  M.a[0][4] = sp;
  M.a[4][4] = sum * ic2 * a.h - l0 * ic2 * ek + np * a.un;
  // Velocity columns: am + ap = su*dun, normal momentum part = nu*dun.
  T su = dif * a.rho / a.c, nu = (sum - l0) * a.rho;
  for (int i = 0; i < 3; i++) {
    M.a[i + 1][0] = l0 * vel[i];
    M.a[i + 1][4] = sp * vel[i] + np * nv[i];
    M.a[0][i + 1] = su * nv[i];
    M.a[4][i + 1] = (su * a.h + nu * a.un) * nv[i] + r0 * vel[i];
    for (int j = 0; j < 3; j++) M.a[i + 1][j + 1] = (su * vel[i] + nu * nv[i]) * nv[j];
    M.a[i + 1][i + 1] += r0;
  }
  return M;
}

// d(conserved)/d(primitive). Incompressible: pseudo-time matrix, a permutation;
// the unused pair is row 4 / column 0 with entry 1 (see the top of this file).
template <class T> CFD_FN Mat5<T> cons_from_prim(Prim<T> q, Params<T> P) {
  Mat5<T> M = mat5_zero<T>();
  if (P.incompressible) {
    M.a[0][4] = T(1);
    M.a[1][1] = T(1);
    M.a[2][2] = T(1);
    M.a[3][3] = T(1);
    M.a[4][0] = T(1);
    return M;
  }
  M.a[0][0] = T(1);
  M.a[1][0] = q.u; M.a[1][1] = q.rho;
  M.a[2][0] = q.v; M.a[2][2] = q.rho;
  M.a[3][0] = q.w; M.a[3][3] = q.rho;
  M.a[4][0] = T(0.5) * (q.u * q.u + q.v * q.v + q.w * q.w);
  M.a[4][1] = q.rho * q.u;
  M.a[4][2] = q.rho * q.v;
  M.a[4][3] = q.rho * q.w;
  M.a[4][4] = T(1) / (P.gamma - T(1));
  return M;
}
