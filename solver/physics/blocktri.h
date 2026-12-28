// 5x5 matrix helpers and the row steps of a block-tridiagonal (Thomas) solve.
// Partial pivoting is required, not optional: the incompressible diagonal block
// has structural zeros on its diagonal (see cons_from_prim in flux.h).
// Row swaps are done by selection between fixed rows, never by a computed array index, and
// there are no early exits: all GPU threads take the same path.
//
// WARNING for GPU kernels (Apple M6, macOS 27.2.1): kernels that keep many 5x5 matrices in
// thread memory gave wrong, changing results once about 2000 threads ran at the same time,
// and correct ones with fewer. The cause looks like overlapping thread memory in the Metal
// compiler or driver; that is not proven. bt_forward therefore works in place and is clean in
// verify/test_physics_metal.mm. Lu5 with lu5_solve_mat inside a line loop is what failed.
// Test every new kernel the same way: full-size dispatch, repeated, compared bit by bit with
// dispatches of 32 threads.
#pragma once
#include "types.h"

// LU factors with row swaps. Bit 5k+i of swaps: rows k and i were exchanged in step k. singular = 1 if a pivot was zero or not a number;
// the pivot is then replaced by 1, so check the flag before using the solution.
template <class T> struct Lu5 { Mat5<T> m; int swaps, singular; };

template <class T> CFD_FN Mat5<T> mat5_zero() {
  Mat5<T> r;
  for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) r.a[i][j] = T(0);
  return r;
}
template <class T> CFD_FN Mat5<T> mat5_identity() {
  Mat5<T> r = mat5_zero<T>();
  for (int i = 0; i < 5; i++) r.a[i][i] = T(1);
  return r;
}
// a + s*b
template <class T> CFD_FN Mat5<T> mat5_axpy(Mat5<T> a, T s, Mat5<T> b) {
  for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) a.a[i][j] += s * b.a[i][j];
  return a;
}
template <class T> CFD_FN Mat5<T> mat5_scale(Mat5<T> a, T s) {
  for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) a.a[i][j] *= s;
  return a;
}
template <class T> CFD_FN Mat5<T> mat5_mul(Mat5<T> a, Mat5<T> b) {
  Mat5<T> r;
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++) {
      T s = T(0);
      for (int k = 0; k < 5; k++) s += a.a[i][k] * b.a[k][j];
      r.a[i][j] = s;
    }
  return r;
}
template <class T> CFD_FN Vec5<T> mat5_vec(Mat5<T> a, Vec5<T> x) {
  Vec5<T> r;
  for (int i = 0; i < 5; i++) {
    T s = T(0);
    for (int k = 0; k < 5; k++) s += a.a[i][k] * x.a[k];
    r.a[i] = s;
  }
  return r;
}

template <class T> CFD_FN Lu5<T> lu5_factor(Mat5<T> a) {
  Lu5<T> f;
  f.swaps = 0;
  f.singular = 0;
  for (int k = 0; k < 5; k++) {
    for (int i = k + 1; i < 5; i++) {
      bool s = cfd_abs(a.a[i][k]) > cfd_abs(a.a[k][k]);
      f.swaps |= s ? 1 << (5 * k + i) : 0;
      for (int j = 0; j < 5; j++) {
        T x = a.a[k][j], y = a.a[i][j];
        a.a[k][j] = s ? y : x;
        a.a[i][j] = s ? x : y;
      }
    }
    bool bad = !(cfd_abs(a.a[k][k]) > T(0));
    f.singular = bad ? 1 : f.singular;
    a.a[k][k] = bad ? T(1) : a.a[k][k];
    T inv = T(1) / a.a[k][k];
    for (int i = k + 1; i < 5; i++) {
      T l = a.a[i][k] * inv;
      a.a[i][k] = l;
      for (int j = k + 1; j < 5; j++) a.a[i][j] -= l * a.a[k][j];
    }
  }
  f.m = a;
  return f;
}
template <class T> CFD_FN Vec5<T> lu5_solve(Lu5<T> f, Vec5<T> b) {
  for (int k = 0; k < 5; k++)
    for (int i = k + 1; i < 5; i++) {
      bool s = ((f.swaps >> (5 * k + i)) & 1) != 0;
      T x = b.a[k], y = b.a[i];
      b.a[k] = s ? y : x;
      b.a[i] = s ? x : y;
    }
  for (int i = 1; i < 5; i++)
    for (int j = 0; j < i; j++) b.a[i] -= f.m.a[i][j] * b.a[j];
  for (int i = 4; i >= 0; i--) {
    for (int j = i + 1; j < 5; j++) b.a[i] -= f.m.a[i][j] * b.a[j];
    b.a[i] /= f.m.a[i][i];
  }
  return b;
}
template <class T> CFD_FN Mat5<T> lu5_solve_mat(Lu5<T> f, Mat5<T> b) {
  for (int c = 0; c < 5; c++) {
    Vec5<T> x;
    for (int i = 0; i < 5; i++) x.a[i] = b.a[i][c];
    x = lu5_solve(f, x);
    for (int i = 0; i < 5; i++) b.a[i][c] = x.a[i];
  }
  return b;
}
template <class T> CFD_FN Mat5<T> mat5_inverse(Mat5<T> a) {
  return lu5_solve_mat(lu5_factor(a), mat5_identity<T>());
}

// Block-tridiagonal line: lo[j] x[j-1] + di[j] x[j] + up[j] x[j+1] = rhs[j].
// Forward, j rising: row[j] = bt_forward(lo, di, up, rhs, row[j-1]); start from bt_start().
// Backward, j falling: x[j] = bt_backward(row[j], x[j+1]), with x beyond the end = 0.
template <class T> struct BtRow { Mat5<T> c; Vec5<T> d; int singular; };

template <class T> CFD_FN BtRow<T> bt_start() {
  BtRow<T> r;
  r.c = mat5_zero<T>();
  for (int i = 0; i < 5; i++) r.d.a[i] = T(0);
  r.singular = 0;
  return r;
}
template <class T> CFD_FN BtRow<T> bt_forward(Mat5<T> lo, Mat5<T> di, Mat5<T> up, Vec5<T> rhs, BtRow<T> prev) {
  // One elimination of [di - lo c | up | rhs - lo d], in place, to keep few values alive.
  for (int i = 0; i < 5; i++)
    for (int k = 0; k < 5; k++) {
      T l = lo.a[i][k];
      for (int j = 0; j < 5; j++) di.a[i][j] -= l * prev.c.a[k][j];
      rhs.a[i] -= l * prev.d.a[k];
    }
  int singular = prev.singular;
  for (int k = 0; k < 5; k++) {
    for (int i = k + 1; i < 5; i++) {
      bool s = cfd_abs(di.a[i][k]) > cfd_abs(di.a[k][k]);
      for (int j = k; j < 5; j++) {
        T x = di.a[k][j], y = di.a[i][j];
        di.a[k][j] = s ? y : x;
        di.a[i][j] = s ? x : y;
      }
      for (int j = 0; j < 5; j++) {
        T x = up.a[k][j], y = up.a[i][j];
        up.a[k][j] = s ? y : x;
        up.a[i][j] = s ? x : y;
      }
      T x = rhs.a[k], y = rhs.a[i];
      rhs.a[k] = s ? y : x;
      rhs.a[i] = s ? x : y;
    }
    bool bad = !(cfd_abs(di.a[k][k]) > T(0));
    singular = bad ? 1 : singular;
    T inv = T(1) / (bad ? T(1) : di.a[k][k]);
    for (int j = k + 1; j < 5; j++) di.a[k][j] *= inv;
    for (int j = 0; j < 5; j++) up.a[k][j] *= inv;
    rhs.a[k] *= inv;
    for (int i = k + 1; i < 5; i++) {
      T l = di.a[i][k];
      for (int j = k + 1; j < 5; j++) di.a[i][j] -= l * di.a[k][j];
      for (int j = 0; j < 5; j++) up.a[i][j] -= l * up.a[k][j];
      rhs.a[i] -= l * rhs.a[k];
    }
  }
  for (int i = 3; i >= 0; i--)
    for (int k = i + 1; k < 5; k++) {
      T l = di.a[i][k];
      for (int j = 0; j < 5; j++) up.a[i][j] -= l * up.a[k][j];
      rhs.a[i] -= l * rhs.a[k];
    }
  BtRow<T> r;
  r.c = up;
  r.d = rhs;
  r.singular = singular;
  return r;
}
template <class T> CFD_FN Vec5<T> bt_backward(BtRow<T> row, Vec5<T> next) {
  Vec5<T> cx = mat5_vec(row.c, next);
  for (int i = 0; i < 5; i++) row.d.a[i] -= cx.a[i];
  return row.d;
}
