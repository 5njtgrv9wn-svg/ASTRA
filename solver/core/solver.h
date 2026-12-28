// CPU solver, templated on the real type. All data are plain arrays over the cell index of DESIGN.md.
// Every loop runs over (block, k, j, i) and writes only its own entry; face (i,j,k) of a direction has the index
// of the cell on its high side. residual() followed by advance() is the full algorithm: there is no other state.
#pragma once
#include <cmath>
#include <vector>
#include "arr.h"
#include "case.h"
#include "mesh.h"
#include "parallel.h"
#include "point.h"

struct Setup { double mach, speed, mu, k_inf, om_inf, beta, suth; bool vortex; int limiter; double a1 = 0.31; int flux = 0, sa = 0; double qcr = 0; };
struct Norms { double r[5]; };                         // rho, momentum, energy, k, omega
struct WallForce { double p[3], f[3], mp[3], mf[3]; }; // pressure and friction force, moments about moment_center
struct WallPoint { double x[3], cp, cf, yplus; };

Setup make_setup(const Case& c, const Grid& g);

template <class T> struct Solver {
  const Case& cs; const Grid& g; const Metrics& m;
  Setup su; Params<T> P; Stream<T> S;
  int sweeps = 20;                                     // most red-black sweeps per iteration; at least 3 are done
  double alpha = 0, vortex_cl = 0;                     // radians
  int ndir;                                            // 2 or 3 directions with fluxes
  struct Row { int b, j, k; };
  std::vector<Row> rows[4];                            // [d]: rows holding faces of direction d; [3]: cells
  std::vector<Row> lines;                              // j-lines: j holds the i index

  // geometry, cast from double
  Arr<T> s[3][3], d[3][3], w[3], vol, dist, defect[3];
  struct FaceData { double s[3], x[3], dist; };        // per boundary face, in double: area vector, centre, wall distance of the cell
  std::vector<FaceData> bf;                            // m is not used any more once the constructor has returned
  std::vector<signed char> btype;                      // boundary type of first-layer ghosts, else -1
  // state and work arrays
  Arr<T> q[7], q_old[7];                               // Prim order
  Arr<Grad<T>> grad;
  Arr<SstPoint<T>> tp;                                 // turbulence point values, first ghost layer filled
  Arr<T> mut;                                          // eddy viscosity; ghost = minus the interior value at walls
  Arr<Flux5<T>> ff, res;                               // face flux of one direction; residual = sum of outward fluxes
  Arr<Turb2<T>> ft, rest;                              // same for k and omega (sources included)
  Arr<SstSource<T>> src;
  Arr<T> md[3];                                // mass flux through faces
  std::vector<Mat5<T>> al[3], ar[3];                   // d(flux)/d(low side), d(flux)/d(high side)
  std::vector<Mat5<T>> cp; std::vector<Lu5<T>> lu;     // factored j-lines
  Arr<T> vdt;                                          // V / dt
  Arr<Vec5<T>> dq;
  Arr<T> dk, dom;
  std::vector<Prim<T>> qout;                           // outside state per boundary face
  double linear_error = 0; int sweeps_used = 0;        // of the last solve_mean(): estimated relative error left
  long limited = 0;                                    // cells whose update was cut in the last iteration

  Solver(const Case& c, const Grid& grid, const Metrics& met, const Setup& setup);
  void set_alpha(double a_rad);
  void set_vortex(double cl);
  void initialize();
  Prim<T> get(size_t c) const { return {q[0][c], q[1][c], q[2][c], q[3][c], q[4][c], q[5][c], q[6][c]}; }
  void put(size_t c, Prim<T> v) { q[0][c] = v.rho; q[1][c] = v.u; q[2][c] = v.v; q[3][c] = v.w; q[4][c] = v.dp; q[5][c] = v.k; q[6][c] = v.om; }

  void fill_ghosts();
  void gradients();
  void turbulence_points();
  void residual();                                     // calls the three above first
  void time_step(double cfl);
  void jacobians();
  void factor_lines();
  void solve_mean();
  void solve_scalar(int v, Arr<T>& x);                 // v = 0: k, 1: omega
  void update();
  void save() { for (int v = 0; v < 7; v++) q_old[v] = q[v]; }
  void restore() { for (int v = 0; v < 7; v++) q[v] = q_old[v]; }
  bool finite() const;
  // One iteration, after residual() was called for the present state.
  void advance(double cfl) {
    save(); time_step(cfl); jacobians(); factor_lines(); solve_mean(); solve_scalar(0, dk); solve_scalar(1, dom); update();
  }

  Norms norms() const;                                 // rms over cells of residual / volume
  Norms roundoff_floor() const;                        // estimate of the same norms made by rounding alone
  std::vector<WallForce> forces() const;               // one per patch, zero for non-walls; solver units, summed in double
  WallPoint wall_point(const BFace& F) const;

  struct FaceGeo { Vec3<T> n; T area; Vec3<T> d; T dn; };
  FaceGeo face_geo(int dir, size_t f) const {
    Vec3<T> v{s[dir][0][f], s[dir][1][f], s[dir][2][f]};
    FaceGeo r; r.area = cfd_sqrt(vdot(v, v)); T i = T(1) / r.area; r.n = {v.x * i, v.y * i, v.z * i};
    r.d = {d[dir][0][f], d[dir][1][f], d[dir][2][f]}; r.dn = cfd_abs(vdot(r.d, r.n));
    return r;
  }
  FaceVisc<T> visc_state(int dir, size_t l, size_t f, Vec3<T> dd, Vec3<T> n) const {   // f: face index, l: low cell, high cell = f
    return face_viscous_state(get(l), get(f), grad[l], grad[f], w[dir][f], dd, n, mut[l], mut[f], tp[l].sigk, tp[f].sigk, tp[l].sigw, tp[f].sigw, P);
  }
  T wall_pressure(const BFace& F) const;
  Vec3<T> outward(const BFace& F) const { Vec3<T> n = face_geo(F.dir, size_t(F.face)).n; return F.side ? n : Vec3<T>{-n.x, -n.y, -n.z}; }
  template <class F> void each_row(int set, F f) const {
    const auto& r = rows[set];
    parallel_range(r.size(), [&](size_t b, size_t e) { for (size_t i = b; i < e; i++) f(r[i]); }, 4);
  }
};
extern template struct Solver<float>;
extern template struct Solver<double>;
