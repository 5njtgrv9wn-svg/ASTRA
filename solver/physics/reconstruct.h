// MUSCL reconstruction, kappa = 1/3, with a choice of limiters, and a third-order WENO scheme.
#pragma once
#include "types.h"

// Value of the middle cell q0 at one of its faces. qm, q0, qp: cells in order of rising index.
// side = +1: face toward qp (the L state of face i+1/2).
// side = -1: face toward qm (the R state of face i-1/2).
// a: difference on the far side of the cell, b: difference across the face.
//
// van Albada: s = (2ab + eps)/(a^2 + b^2 + eps), cut at 0 at extrema. eps = 1e-10 means that
// differences below about 1e-5 are treated as smooth, so float32 noise in uniform flow does
// not switch the limiter. That fits rho, velocity and dp, which are of order 1 in solver
// units. It does not fit k (about 1e-9 to 1e-2), whose small values would go unlimited.
// minmod: the smaller slope of the two; the most dissipative and least prone to wiggles.
// Koren: the kappa = 1/3 value, cut only where it would leave twice either slope; the sharpest limiter here.
// WENO: weights 1/3 and 2/3 for the far and near slope on smooth data (third order), moved to the
// smaller slope at a jump by the Z weights (Borges et al. 2008). Extrema are not cut.
template <class T> CFD_FN T muscl(T qm, T q0, T qp, int side, Params<T> P) {
  T a = side > 0 ? q0 - qm : q0 - qp;
  T b = side > 0 ? qp - q0 : qm - q0;
  if (P.limiter == CFD_LIM_MINMOD || P.limiter == CFD_LIM_KOREN) {
    if (!(a * b > T(0))) return q0;
    T x = cfd_abs(a), y = cfd_abs(b), sg = b > T(0) ? T(1) : T(-1);
    if (P.limiter == CFD_LIM_MINMOD) return q0 + T(0.5) * sg * cfd_min(x, y);
    return q0 + T(0.5) * sg * cfd_min(cfd_min(T(2) * x, T(2) * y), (x + T(2) * y) / T(3));
  }
  if (P.limiter == CFD_LIM_WENO) {
    T eps = T(1e-10), ba = a * a, bb = b * b, tau = cfd_abs(ba - bb);
    T wa = T(1) + tau / (ba + eps), wb = T(2) * (T(1) + tau / (bb + eps));
    return q0 + T(0.5) * (wa * a + wb * b) / (wa + wb);
  }
  T kap = T(1) / T(3), s = T(1);
  if (P.limiter == CFD_LIM_ALBADA) {
    T eps = T(1e-10);
    s = cfd_max(T(0), (T(2) * a * b + eps) / (a * a + b * b + eps));
  }
  return q0 + T(0.25) * s * ((T(1) - kap * s) * a + (T(1) + kap * s) * b);
}
