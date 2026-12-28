// Shared by C++ (float and double), Metal (float) and later CUDA.
// Rules for every file in physics/:
//  - header only, templates on T, no std::, no pointers, no exceptions, no recursion
//  - pass structs by value and return structs; for an output reference write CFD_REF(X) x
//  - literals as T(0.5), never 0.5
//  - maths through cfd_sqrt, cfd_max ... below
#pragma once
#ifdef __METAL_VERSION__
#include <metal_stdlib>
#define CFD_FN inline
#define CFD_REF(X) thread X&
template <class T> CFD_FN T cfd_sqrt(T a) { return metal::sqrt(a); }
template <class T> CFD_FN T cfd_abs(T a) { return metal::fabs(a); }
template <class T> CFD_FN T cfd_max(T a, T b) { return metal::max(a, b); }
template <class T> CFD_FN T cfd_min(T a, T b) { return metal::min(a, b); }
template <class T> CFD_FN T cfd_tanh(T a) { return metal::tanh(a); }
template <class T> CFD_FN T cfd_pow(T a, T b) { return metal::pow(a, b); }
#else
#include <cmath>
#if defined(__CUDACC__)
#define CFD_FN __host__ __device__ inline
#else
#define CFD_FN inline
#endif
#define CFD_REF(X) X&
template <class T> CFD_FN T cfd_sqrt(T a) { return std::sqrt(a); }
template <class T> CFD_FN T cfd_abs(T a) { return std::fabs(a); }
template <class T> CFD_FN T cfd_max(T a, T b) { return a > b ? a : b; }
template <class T> CFD_FN T cfd_min(T a, T b) { return a < b ? a : b; }
template <class T> CFD_FN T cfd_tanh(T a) { return std::tanh(a); }
template <class T> CFD_FN T cfd_pow(T a, T b) { return std::pow(a, b); }
#endif

// Cell state. dp = p - p_inf. Incompressible: rho = 1 always.
template <class T> struct Prim { T rho, u, v, w, dp, k, om; };

// Flux or residual of the mean flow, integrated over a face.
// Compressible: mass, momentum, energy. Incompressible: c0 = beta * volume flux, e = 0.
template <class T> struct Flux5 { T c0, mx, my, mz, e; };

template <class T> struct Vec3 { T x, y, z; };
template <class T> struct Mat5 { T a[5][5]; };
template <class T> struct Vec5 { T a[5]; };

// Gradients of u, v, w, temperature, k, omega.
template <class T> struct Grad { Vec3<T> u, v, w, t, k, om; };

#define CFD_LIM_NONE 0
#define CFD_LIM_ALBADA 1
#define CFD_LIM_MINMOD 2
#define CFD_LIM_KOREN 3
#define CFD_LIM_WENO 4
#define CFD_FLUX_ROE 0
#define CFD_FLUX_HLLC 1
#define CFD_FLUX_AUSM 2

// Constants of the run. Same struct for both equation sets.
template <class T> struct Params {
  T gamma, p_inf;        // compressible: 1.4, 1/gamma.  incompressible: p_inf = 0
  T prandtl, prandtl_t;  // 0.72, 0.90
  T mu_inf;              // free-stream viscosity in solver units
  T suth;                // Sutherland constant / free-stream temperature
  T beta;                // artificial compressibility (incompressible only)
  T entropy_fix;         // fraction of the spectral radius
  T k_inf, om_inf;       // free-stream turbulence
  int incompressible;    // 0 or 1
  int sst_vorticity;     // 1: production mu_t * Omega^2 (SST-Vm), 0: mu_t * S^2 (SSTm)
  int limiter;           // CFD_LIM_* below
  T a1;                  // SST cap on the turbulent stress: 0.31 standard, 0.355 after Georgiadis and Yoder for shocks
  int flux;              // CFD_FLUX_* below; the incompressible set has Roe only
  int sa;                // 1: Spalart-Allmaras. Then Prim.k holds nu-tilde and Prim.om is a constant without use
  T qcr;                 // quadratic stress correction QCR2000: 0 off, 0.3 on
  T mach;                // free stream, for the low-speed scaling of AUSM+-up
};
