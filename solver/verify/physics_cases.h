// Inputs and one evaluation of every physics function, shared by the C++ and Metal tests.
// Also compiled as Metal, so it follows the rules of physics/types.h.
#pragma once
#include "../physics/blocktri.h"
#include "../physics/flux.h"
#include "../physics/reconstruct.h"
#include "../physics/sa.h"
#include "../physics/schemes.h"
#include "../physics/sst.h"
#include "../physics/viscous.h"

template <class T> struct CaseIn {
  Prim<T> L, R;
  Grad<T> g;
  Vec3<T> n;
  T area, mu, mut, d;
  Params<T> P;
};

template <class T> struct CaseOut {
  Flux5<T> phys, roe, visc;
  Mat5<T> jac, absm, cons, vjac;
  T temp, visco, rad, mu_left, mu_right;
  SstPoint<T> sst;
  SstSource<T> src;
  Turb2<T> adv, dif;
  T omw;
  Vec5<T> sol, line0, line1;
  int singular;
};

template <class T> CFD_FN CaseOut<T> eval_case(CaseIn<T> c) {
  CaseOut<T> o;
  Params<T> P = c.P;
  o.phys = physical_flux(c.L, c.n, c.area, P);
  o.roe = roe_flux(c.L, c.R, c.n, c.area, P);
  o.visc = viscous_flux(c.L, c.g, c.n, c.area, c.mu, c.mut, P);
  o.jac = flux_jacobian(c.L, c.n, c.area, P);
  o.absm = roe_abs_matrix(c.L, c.R, c.n, c.area, P);
  o.cons = cons_from_prim(c.L, P);
  o.vjac = viscous_jacobian_thin(c.L, c.d, c.n, c.area, c.mu, c.mut, P);
  o.temp = temperature(c.L, P);
  o.visco = viscosity(o.temp, P);
  o.rad = spectral_radius(c.L, c.n, c.area, P);
  o.mu_left = muscl(c.L.u, c.R.u, c.L.v, 1, P);
  o.mu_right = muscl(c.L.u, c.R.u, c.L.v, -1, P);
  o.sst = sst_point(c.L, c.g, c.mu, c.d, P);
  o.src = sst_source(o.sst, c.L, c.g, P);
  T md = mass_flux(o.phys, P);
  o.adv = sst_advective_flux(md, c.L.k, c.L.om, c.R.k, c.R.om);
  o.dif = sst_diffusive_flux(c.g, c.n, c.area, c.mu, o.sst.mut, o.sst.sigk, o.sst.sigw);
  o.omw = omega_wall(c.mu, P.incompressible ? T(1) : c.L.rho, c.d);
  // Two-cell implicit line, built the way the solver builds its blocks.
  Mat5<T> di = mat5_axpy(mat5_axpy(mat5_scale(o.cons, T(4) * o.rad), T(0.5), o.absm), T(0.5), o.jac);
  Mat5<T> up = mat5_axpy(mat5_scale(o.jac, T(0.5)), T(-0.5), o.absm);
  Mat5<T> lo = mat5_axpy(mat5_scale(o.jac, T(-0.5)), T(-0.5), o.absm);
  Vec5<T> b;
  b.a[0] = o.phys.c0; b.a[1] = o.phys.mx; b.a[2] = o.phys.my; b.a[3] = o.phys.mz; b.a[4] = o.phys.e;
  Lu5<T> f = lu5_factor(di);
  o.sol = lu5_solve(f, b);
  BtRow<T> r0 = bt_forward(lo, di, up, b, bt_start<T>());
  BtRow<T> r1 = bt_forward(lo, di, up, b, r0);
  Vec5<T> zero;
  for (int i = 0; i < 5; i++) zero.a[i] = T(0);
  o.line1 = bt_backward(r1, zero);
  o.line0 = bt_backward(r0, o.line1);
  o.singular = f.singular + r1.singular;
  return o;
}

// Implicit block row j of a test line, built from three neighbouring cells as in the solver.
template <class T> struct LineRow { Mat5<T> lo, di, up; Vec5<T> b; };
template <class T> CFD_FN LineRow<T> line_row(Prim<T> m, CaseIn<T> c, Prim<T> p) {
  LineRow<T> r;
  T h = T(0.5), one = T(1);
  Mat5<T> Ml = roe_abs_matrix(m, c.L, c.n, one, c.P), Mr = roe_abs_matrix(c.L, p, c.n, one, c.P);
  r.lo = mat5_axpy(mat5_scale(flux_jacobian(m, c.n, one, c.P), -h), -h, Ml);
  r.up = mat5_axpy(mat5_scale(flux_jacobian(p, c.n, one, c.P), h), -h, Mr);
  r.di = mat5_axpy(mat5_axpy(mat5_scale(cons_from_prim(c.L, c.P), T(2)), h, Ml), h, Mr);
  r.b.a[0] = c.R.u; r.b.a[1] = c.R.v; r.b.a[2] = c.R.w; r.b.a[3] = c.R.dp;
  r.b.a[4] = c.P.incompressible ? T(0) : c.R.rho;
  return r;
}
