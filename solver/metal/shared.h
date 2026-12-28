// Layout shared by the GPU kernels and the C++ side. Rules of physics/types.h apply.
#pragma once
#include "../core/point.h"

// N = cells including ghosts. Every array is indexed like the CPU arrays (DESIGN.md).
// geo, q, tv: one array after the other, entry [field * N + cell].
#define GEO_S 0      // s[dir][xyz]: 3 dir + xyz
#define GEO_D 9      // d[dir][xyz]
#define GEO_W 18     // w[dir]
#define GEO_VOL 21
#define GEO_DIST 22
#define GEO_DEF 23   // closure defect
#define GEO_FIELDS 26
#define TV_MUT 0     // turbulence values
#define TV_SIGK 1
#define TV_SIGW 2
#define TV_DK 3      // implicit destruction
#define TV_DOM 4
#define TV_FIELDS 5

// Buffer slots. Buffers of the residual and of the implicit step share memory where their
// lifetimes do not overlap: DINV = GRAD + FF, SC = CP.
#define B_ARG 0
#define B_CONST 1
#define B_GEO 2
#define B_Q 3
#define B_QOLD 4
#define B_GRAD 5
#define B_FF 6
#define B_RES 7
#define B_TV 8
#define B_MD 9
#define B_VDT 10
#define B_DINV 11
#define B_CP 12
#define B_LO 13
#define B_DQ 14
#define B_WORK 15     // half-solved lines
#define B_X 16
#define B_SC 17
#define B_BTYPE 19
#define B_DST 20
#define B_SRC 21
#define B_FACE 22
#define B_QOUT 23
#define B_COUNT 24
#define B_NORM 25
#define B_LINE 26     // per j-line: squared change and squared size of dq
#define B_PART 27     // sums of 64 lines
#define B_CTL 28      // GpuControl
#define B_INDIRECT 29 // threadgroup counts of the sweep dispatches, zero once the sweeps have converged
#define B_FULL 30     // the same, never zero

// One dispatch: a block (or a list), and the first thread's position in it.
struct GpuArg { int off, ni, nj, nk, dir, first, bi, bj, bk; };   // first: first row or line of the block
struct GpuConst { Params<float> P; Stream<float> S; int N, ndir, two_d, lines, dispatches; float inv_cfl; };
struct GpuFace { int cell, inward, face, dir, side, type, out; };
struct GpuFlux { Flux5<float> f; Turb2<float> t; };          // also the residual
struct GpuPair { float k, om; };
struct GpuControl { float prev, error; int done, used, total; };   // total: sweeps since clear_counts()
struct GpuScalar { GpuPair inv, lo, c, im, ip, km, kp; };     // factored k and omega lines, i and k couplings

// ---- Products of the implicit matrices with a vector, without forming them ----

// flux_jacobian(q, n, area, P) * x
template <class T> CFD_FN Vec5<T> flux_jacobian_times(Prim<T> q, Vec3<T> n, T area, Vec5<T> x, Params<T> P) {
  Vec5<T> r;
  T un = dot3(q.u, q.v, q.w, n) * area, dun = dot3(x.a[1], x.a[2], x.a[3], n) * area, dpa = x.a[4] * area;
  if (P.incompressible) {
    r.a[0] = P.beta * dun;
    r.a[1] = un * x.a[1] + q.u * dun + dpa * n.x;
    r.a[2] = un * x.a[2] + q.v * dun + dpa * n.y;
    r.a[3] = un * x.a[3] + q.w * dun + dpa * n.z;
    r.a[4] = T(0);
    return r;
  }
  T g = P.gamma / (P.gamma - T(1));
  T ek = T(0.5) * (q.u * q.u + q.v * q.v + q.w * q.w);
  T dm = x.a[0] * un + q.rho * dun, m = q.rho * un;
  r.a[0] = dm;
  r.a[1] = dm * q.u + m * x.a[1] + dpa * n.x;
  r.a[2] = dm * q.v + m * x.a[2] + dpa * n.y;
  r.a[3] = dm * q.w + m * x.a[3] + dpa * n.z;
  r.a[4] = g * ((P.p_inf + q.dp) * dun + x.a[4] * un) + dm * ek + m * (q.u * x.a[1] + q.v * x.a[2] + q.w * x.a[3]);
  return r;
}

// viscous_jacobian_thin(q, dist, n, area, mu, mut, P) * x
template <class T>
CFD_FN Vec5<T> viscous_jacobian_times(Prim<T> q, T dist, Vec3<T> n, T area, T mu, T mut, Vec5<T> x, Params<T> P) {
  Vec5<T> r;
  T m = (mu + mut) * area / dist, cn = P.incompressible ? T(1) : T(1) / T(3);
  T s = cn * dot3(x.a[1], x.a[2], x.a[3], n);
  r.a[0] = T(0);
  r.a[1] = m * (x.a[1] + s * n.x);
  r.a[2] = m * (x.a[2] + s * n.y);
  r.a[3] = m * (x.a[3] + s * n.z);
  r.a[4] = T(0);
  if (!P.incompressible) {
    T cond = (mu / P.prandtl + mut / P.prandtl_t) / (P.gamma - T(1)) * area / dist;
    r.a[4] = q.u * r.a[1] + q.v * r.a[2] + q.w * r.a[3] + cond / q.rho * (P.gamma * x.a[4] - temperature(q, P) * x.a[0]);
  }
  return r;
}

// Off-diagonal product of one face with states L (low side) and R:
// low = 1:  al * x = (0.5 (A(L) + M) + J) x;   low = 0:  ar * x = (0.5 (A(R) - M) - J) x.
template <class T>
CFD_FN Vec5<T> face_matrix_times(int low, Prim<T> L, Prim<T> R, T wl, Vec3<T> n, T area, T dn, T mut, Vec5<T> x, Params<T> P) {
  Prim<T> z = Prim<T>{T(0), T(0), T(0), T(0), T(0), T(0), T(0)};
  Prim<T> xp = Prim<T>{x.a[0], x.a[1], x.a[2], x.a[3], x.a[4], T(0), T(0)};
  Flux5<T> M = roe_dissipation(roe_average(L, R, n, P), z, xp, n, P);
  Vec5<T> A = flux_jacobian_times(low ? L : R, n, area, x, P);
  Prim<T> a = face_mean(L, R, wl);
  Vec5<T> J = viscous_jacobian_times(a, dn, n, area, viscosity(temperature(a, P), P), mut, x, P);
  T s = low ? T(1) : T(-1), h = T(0.5) * area * s;
  A.a[0] = T(0.5) * A.a[0] + h * M.c0;
  A.a[1] = T(0.5) * A.a[1] + h * M.mx + s * J.a[1];
  A.a[2] = T(0.5) * A.a[2] + h * M.my + s * J.a[2];
  A.a[3] = T(0.5) * A.a[3] + h * M.mz + s * J.a[3];
  A.a[4] = T(0.5) * A.a[4] + h * M.e + s * J.a[4];
  return A;
}

// Inverse in place by Gauss-Jordan elimination. Rows are swapped by selection, as in blocktri.h.
template <class T> CFD_FN Mat5<T> mat5_invert_in_place(Mat5<T> a) {
  int swaps = 0;
  for (int k = 0; k < 5; k++) {
    for (int i = k + 1; i < 5; i++) {
      bool s = cfd_abs(a.a[i][k]) > cfd_abs(a.a[k][k]);
      swaps |= s ? 1 << (5 * k + i) : 0;
      for (int j = 0; j < 5; j++) {
        T x = a.a[k][j], y = a.a[i][j];
        a.a[k][j] = s ? y : x;
        a.a[i][j] = s ? x : y;
      }
    }
    T inv = T(1) / a.a[k][k];
    a.a[k][k] = T(1);
    for (int j = 0; j < 5; j++) a.a[k][j] *= inv;
    for (int i = 0; i < 5; i++) {
      if (i == k) continue;
      T l = a.a[i][k];
      a.a[i][k] = T(0);
      for (int j = 0; j < 5; j++) a.a[i][j] -= l * a.a[k][j];
    }
  }
  for (int k = 4; k >= 0; k--)
    for (int i = 4; i > k; i--) {
      bool s = ((swaps >> (5 * k + i)) & 1) != 0;
      for (int j = 0; j < 5; j++) {
        T x = a.a[j][k], y = a.a[j][i];
        a.a[j][k] = s ? y : x;
        a.a[j][i] = s ? x : y;
      }
    }
  return a;
}
