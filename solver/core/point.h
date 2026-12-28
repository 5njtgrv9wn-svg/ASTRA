// Per-face and per-cell formulas that are not physics proper: ghost states, boundary fluxes, corrected
// gradients. Same rules as physics/types.h (no std::, no pointers), so Metal can include it.
#pragma once
#include "../physics/flux.h"
#include "../physics/reconstruct.h"
#include "../physics/sa.h"
#include "../physics/schemes.h"
#include "../physics/viscous.h"

// Same numbers as BcType in mesh.h.
#define CFD_WALL 0
#define CFD_FARFIELD 1
#define CFD_SYMMETRY 2
#define CFD_INFLOW 3
#define CFD_OUTFLOW 4
#define CFD_SLIP 5

// Free-stream direction and speed in solver units.
template <class T> struct Stream { Vec3<T> dir; T speed; };

template <class T> CFD_FN T vdot(Vec3<T> a, Vec3<T> b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
template <class T> CFD_FN Vec3<T> reflect(Vec3<T> a, Vec3<T> n) {
  T s = T(2) * vdot(a, n);
  return Vec3<T>{a.x - s * n.x, a.y - s * n.y, a.z - s * n.z};
}

// Weighted mean of two cell gradients, with the component along the line of centres d replaced by the
// difference of the two cell values: g = m + (dq - m.d) d / |d|^2.
template <class T> CFD_FN Vec3<T> face_gradient(Vec3<T> a, Vec3<T> b, T wl, T dq, Vec3<T> d, T inv_d2) {
  T wr = T(1) - wl;
  Vec3<T> m = Vec3<T>{wl * a.x + wr * b.x, wl * a.y + wr * b.y, wl * a.z + wr * b.z};
  T c = (dq - vdot(m, d)) * inv_d2;
  return Vec3<T>{m.x + c * d.x, m.y + c * d.y, m.z + c * d.z};
}

// The same for k and omega, with the part that does not come from the two cells limited to the size of the part that does.
// On skewed cells beside a trailing edge the neighbour gradients can be so large that the diffusive flux would run from the
// lower to the higher value and drive omega to its floor. Where the mesh is orthogonal nothing is cut.
template <class T> CFD_FN Vec3<T> face_gradient_limited(Vec3<T> a, Vec3<T> b, T wl, T dq, Vec3<T> d, T inv_d2, Vec3<T> n) {
  T wr = T(1) - wl;
  Vec3<T> m = Vec3<T>{wl * a.x + wr * b.x, wl * a.y + wr * b.y, wl * a.z + wr * b.z};
  T c = vdot(m, d) * inv_d2, two = dq * inv_d2;
  m = Vec3<T>{m.x - c * d.x, m.y - c * d.y, m.z - c * d.z};
  T side = cfd_abs(vdot(m, n)), most = cfd_abs(two * vdot(d, n));
  T t = side > most ? most / side : T(1);
  return Vec3<T>{t * m.x + two * d.x, t * m.y + two * d.y, t * m.z + two * d.z};
}

// Gradient in the mirror image of a cell.
template <class T> CFD_FN Grad<T> reflect_grad(Grad<T> g, Vec3<T> n) {
  Vec3<T> u = reflect(g.u, n), v = reflect(g.v, n), w = reflect(g.w, n);
  Vec3<T> cx = reflect(Vec3<T>{u.x, v.x, w.x}, n);
  Vec3<T> cy = reflect(Vec3<T>{u.y, v.y, w.y}, n);
  Vec3<T> cz = reflect(Vec3<T>{u.z, v.z, w.z}, n);
  g.u = Vec3<T>{cx.x, cy.x, cz.x};
  g.v = Vec3<T>{cx.y, cy.y, cz.y};
  g.w = Vec3<T>{cx.z, cy.z, cz.z};
  g.t = reflect(g.t, n); g.k = reflect(g.k, n); g.om = reflect(g.om, n);
  return g;
}

// Boundary state from characteristics. n points out of the domain. qi: interior cell, qo: outside state.
template <class T> CFD_FN Prim<T> farfield_state(Prim<T> qi, Prim<T> qo, Vec3<T> n, Params<T> P) {
  T ui = dot3(qi.u, qi.v, qi.w, n), uo = dot3(qo.u, qo.v, qo.w, n);
  Prim<T> b;
  if (P.incompressible) {
    // Along lam+- = un +- sqrt(un^2 + beta) the quantity dp + lam un is carried; lam+ leaves, lam- enters.
    T um = T(0.5) * (ui + uo), c = cfd_sqrt(um * um + P.beta);
    T lp = um + c, lm = um - c;
    T un = ((qi.dp + lp * ui) - (qo.dp + lm * uo)) / (lp - lm);
    b = un > T(0) ? qi : qo;
    T ub = un > T(0) ? ui : uo;
    b.rho = T(1);
    b.dp = qi.dp + lp * (ui - un);
    b.u += (un - ub) * n.x; b.v += (un - ub) * n.y; b.w += (un - ub) * n.z;
    return b;
  }
  // Linear characteristics about the mean state: dp + rho c un leaves, dp - rho c un enters, entropy and
  // tangential velocity follow the flow. Unlike un +- 2c/(gamma-1), this stays right when the entropy differs
  // on the two sides, as in a wake.
  T r = T(0.5) * (qi.rho + qo.rho), um = T(0.5) * (ui + uo);
  T c2 = P.gamma * (P.p_inf + T(0.5) * (qi.dp + qo.dp)) / r, c = cfd_sqrt(c2);
  if (um >= c) return qi;
  if (um <= -c) return qo;
  T un = T(0.5) * (ui + uo + (qi.dp - qo.dp) / (r * c));
  T dp = T(0.5) * (qi.dp + qo.dp + r * c * (ui - uo));
  b = un > T(0) ? qi : qo;
  T ub = un > T(0) ? ui : uo;
  b.rho += (dp - b.dp) / c2;
  b.dp = dp;
  b.u += (un - ub) * n.x; b.v += (un - ub) * n.y; b.w += (un - ub) * n.z;
  return b;
}

// Total pressure, total temperature and flow direction of the free stream; one characteristic from inside.
template <class T> CFD_FN Prim<T> inflow_state(Prim<T> qi, Vec3<T> n, Stream<T> S, Params<T> P) {
  T ui = dot3(qi.u, qi.v, qi.w, n);
  T cs = -vdot(S.dir, n);                     // > 0 when the stream enters
  T U2 = S.speed * S.speed, vel;
  Prim<T> b;
  b.k = P.k_inf; b.om = P.om_inf;
  if (P.incompressible) {
    T lp = ui + cfd_sqrt(ui * ui + P.beta);
    T r = qi.dp + lp * ui;
    vel = cfd_max(-lp * cs + cfd_sqrt(cfd_max(lp * lp * cs * cs - T(2) * r + U2, T(0))), T(0));
    b.rho = T(1);
    b.dp = T(0.5) * (U2 - vel * vel);
  } else {
    T g1 = P.gamma - T(1);
    T ci = cfd_sqrt(P.gamma * (P.p_inf + qi.dp) / qi.rho);
    T r = ui + T(2) * ci / g1;
    T c02 = T(1) + T(0.5) * g1 * U2;          // total enthalpy; a_inf = 1
    T i2 = T(1) / (cs * cs);
    T A = T(1) + T(2) * i2 / g1, B = -T(2) * r * i2, C = T(0.5) * g1 * r * r * i2 - c02;
    T c = (-B + cfd_sqrt(cfd_max(B * B - T(4) * A * C, T(0)))) / (T(2) * A);
    vel = cfd_max((T(2) * c / g1 - r) / cs, T(0));
    T t = T(1) + T(0.5) * g1 * (U2 - vel * vel);   // temperature; T_inf = 1
    b.rho = cfd_pow(t, T(1) / g1);
    b.dp = P.p_inf * (b.rho * t - T(1));
  }
  b.u = vel * S.dir.x; b.v = vel * S.dir.y; b.w = vel * S.dir.z;
  return b;
}

// Static pressure p_inf; the rest from inside by characteristics.
template <class T> CFD_FN Prim<T> outflow_state(Prim<T> qi, Vec3<T> n, Params<T> P) {
  T ui = dot3(qi.u, qi.v, qi.w, n), un;
  Prim<T> b = qi;
  b.dp = T(0);
  if (P.incompressible) {
    un = ui + qi.dp / (ui + cfd_sqrt(ui * ui + P.beta));
  } else {
    T c = cfd_sqrt(P.gamma * (P.p_inf + qi.dp) / qi.rho);
    if (ui >= c) return qi;
    b.rho = qi.rho - qi.dp / (c * c);
    un = ui + qi.dp / (qi.rho * c);
  }
  b.u += (un - ui) * n.x; b.v += (un - ui) * n.y; b.w += (un - ui) * n.z;
  return b;
}

// Ghost cell value. qi: the interior cell it mirrors; for the three open types pass the first interior cell
// for both ghost layers. n: unit normal out of the domain. qo: outside state (free stream or with vortex).
template <class T> CFD_FN Prim<T> ghost_state(int type, Prim<T> qi, Prim<T> qo, Vec3<T> n, T om_wall, Stream<T> S, Params<T> P) {
  if (type == CFD_WALL) {
    qi.u = -qi.u; qi.v = -qi.v; qi.w = -qi.w; qi.k = -qi.k;
    if (!P.sa) qi.om = T(2) * om_wall - qi.om;
    return qi;
  }
  if (type == CFD_SYMMETRY || type == CFD_SLIP) {
    Vec3<T> v = reflect(Vec3<T>{qi.u, qi.v, qi.w}, n);
    qi.u = v.x; qi.v = v.y; qi.w = v.z;
    return qi;
  }
  if (type == CFD_FARFIELD) return farfield_state(qi, qo, n, P);
  if (type == CFD_INFLOW) return inflow_state(qi, n, S, P);
  return outflow_state(qi, n, P);
}

// Convective flux through a boundary face. n, area: as stored (toward increasing index).
// qg: ghost value; dpw: wall pressure for closed boundaries.
template <class T> CFD_FN Flux5<T> boundary_convective(int type, Prim<T> qg, T dpw, Vec3<T> n, T area, Params<T> P) {
  if (type == CFD_WALL || type == CFD_SYMMETRY || type == CFD_SLIP)
    return Flux5<T>{T(0), dpw * n.x * area, dpw * n.y * area, dpw * n.z * area, T(0)};
  return physical_flux(qg, n, area, P);
}

// Everything the viscous fluxes of one face need. wl: weight of the low side.
template <class T> struct FaceVisc { Prim<T> q; Grad<T> g; T mu, mut, sigk, sigw; };

template <class T> CFD_FN Prim<T> face_mean(Prim<T> L, Prim<T> R, T wl) {
  T wr = T(1) - wl;
  return Prim<T>{wl * L.rho + wr * R.rho, wl * L.u + wr * R.u, wl * L.v + wr * R.v, wl * L.w + wr * R.w,
                 wl * L.dp + wr * R.dp, wl * L.k + wr * R.k, wl * L.om + wr * R.om};
}

template <class T> CFD_FN FaceVisc<T> face_viscous_state(Prim<T> L, Prim<T> R, Grad<T> gl, Grad<T> gr, T wl, Vec3<T> d, Vec3<T> n,
                                                         T mutl, T mutr, T skl, T skr, T swl, T swr, Params<T> P) {
  FaceVisc<T> f;
  T wr = T(1) - wl, i2 = T(1) / vdot(d, d);
  f.q = face_mean(L, R, wl);
  f.g.u = face_gradient(gl.u, gr.u, wl, R.u - L.u, d, i2);
  f.g.v = face_gradient(gl.v, gr.v, wl, R.v - L.v, d, i2);
  f.g.w = face_gradient(gl.w, gr.w, wl, R.w - L.w, d, i2);
  f.g.t = face_gradient(gl.t, gr.t, wl, temperature(R, P) - temperature(L, P), d, i2);
  f.g.k = face_gradient_limited(gl.k, gr.k, wl, R.k - L.k, d, i2, n);
  f.g.om = face_gradient_limited(gl.om, gr.om, wl, R.om - L.om, d, i2, n);
  f.mu = viscosity(temperature(f.q, P), P);
  f.mut = cfd_max(wl * mutl + wr * mutr, T(0));
  f.sigk = wl * skl + wr * skr; f.sigw = wl * swl + wr * swr;
  return f;
}

// J (I - B), with B = d(ghost)/d(interior) for closed boundaries.
// Wall: velocity changes sign. Symmetry and slip: mirrored velocity.
template <class T> CFD_FN Mat5<T> times_one_minus_ghost(Mat5<T> J, int type, Vec3<T> n) {
  Mat5<T> r = mat5_zero<T>();
  T nv[3] = {n.x, n.y, n.z};
  for (int i = 0; i < 5; i++) {
    if (type == CFD_WALL) { for (int j = 1; j < 4; j++) r.a[i][j] = T(2) * J.a[i][j]; }
    else {
      T s = T(0);
      for (int j = 0; j < 3; j++) s += J.a[i][j + 1] * nv[j];
      for (int j = 0; j < 3; j++) r.a[i][j + 1] = T(2) * s * nv[j];
    }
  }
  return r;
}
