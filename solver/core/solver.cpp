#include "solver.h"
#include <atomic>
#include <limits>

Setup make_setup(const Case& c, const Grid& g) {
  Setup s;
  s.mach = c.mach;
  s.speed = c.incompressible ? 1 : c.mach;
  s.mu = s.speed * c.reynolds_length / c.reynolds;
  s.k_inf = c.incompressible ? c.k_over_a2 / (c.mach * c.mach) : c.k_over_a2;
  s.om_inf = s.k_inf / (c.mut_over_mu * s.mu);
  s.beta = c.beta > 0 ? c.beta : 4.0;
  s.suth = 198.6 / (1.8 * c.temperature_K);          // 198.6 R
  s.limiter = c.limiter >= 0 ? c.limiter : (c.mach >= 0.6 ? 1 : 0);
  bool far = false, wall = false, other = false;
  for (auto& p : g.patches) { far |= p.type == BC_FARFIELD; wall |= p.type == BC_WALL; other |= p.type == BC_INFLOW_TOTAL || p.type == BC_OUTFLOW_PRESSURE; }
  s.flux = c.flux; s.sa = c.sa; s.qcr = c.qcr ? 0.3 : 0;
  if (c.incompressible && s.flux != CFD_FLUX_ROE) throw std::runtime_error("the incompressible equations have the Roe flux only");
  if (s.sa) { s.k_inf = 3 * s.mu; s.om_inf = 1; }    // nu-tilde of the free stream (rho_inf = 1); omega is not used
  s.vortex = c.vortex >= 0 ? c.vortex == 1 : (g.two_d && far && wall && !other);
  if (s.vortex && !g.two_d) throw std::runtime_error("farfield_vortex needs a 2-D mesh");
  return s;
}

template <class T> Solver<T>::Solver(const Case& c, const Grid& grid, const Metrics& met, const Setup& setup)
    : cs(c), g(grid), m(met), su(setup) {
  P.gamma = T(1.4); P.p_inf = c.incompressible ? T(0) : T(1.0 / 1.4);
  P.prandtl = T(0.72); P.prandtl_t = T(0.90);
  P.mu_inf = T(su.mu); P.suth = T(su.suth); P.beta = T(su.beta);
  P.entropy_fix = T(0.05);
  P.k_inf = T(su.k_inf); P.om_inf = T(su.om_inf);
  P.incompressible = c.incompressible; P.sst_vorticity = c.vorticity_production; P.limiter = su.limiter; P.a1 = T(su.a1);
  P.flux = su.flux; P.sa = su.sa; P.qcr = T(su.qcr); P.mach = T(su.mach);
  S.speed = T(su.speed);
  ndir = g.two_d ? 2 : 3;

  for (int b = 0; b < int(g.blocks.size()); b++) {
    const Block& B = g.blocks[size_t(b)];
    for (int v = 0; v < 4; v++) for (int k = 0; k < B.nk + (v == 2); k++) for (int j = 0; j < B.nj + (v == 1); j++) rows[v].push_back({b, j, k});
    for (int k = 0; k < B.nk; k++) for (int i = 0; i < B.ni; i++) lines.push_back({b, i, k});
  }
  size_t N = size_t(g.total);
  auto cast = [&](const Arr<double>& a, Arr<T>& b) { b.zeros(N); for (size_t i = 0; i < N; i++) b[i] = T(a[i]); };
  for (int e = 0; e < 3; e++) {
    for (int x = 0; x < 3; x++) { cast(m.s[e][x], s[e][x]); cast(m.d[e][x], d[e][x]); }
    cast(m.w[e], w[e]); defect[e].zeros(N); md[e].zeros(N);
  }
  cast(m.vol, vol); cast(m.dist, dist);
  // What is left of the closed-surface sum after rounding the face vectors.
  for (auto& B : g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
    size_t c0 = size_t(B.cell(i, j, k));
    for (int x = 0; x < 3; x++) {
      double t = 0;
      for (int e = 0; e < ndir; e++) t += double(s[e][x][c0 + size_t(B.stride(e))]) - double(s[e][x][c0]);
      defect[x][c0] = T(t);
    }
  }
  btype.assign(N, -1);
  for (auto& F : g.bfaces) btype[size_t(F.cell - F.inward)] = static_cast<signed char>(F.type);
  for (int v = 0; v < 7; v++) { q[v].zeros(N); q_old[v].zeros(N); }
  grad.zeros(N); tp.zeros(N); mut.zeros(N); ff.zeros(N); res.zeros(N); ft.zeros(N); rest.zeros(N); src.zeros(N);
  vdt.zeros(N); dq.zeros(N); dk.zeros(N); dom.zeros(N);
  for (auto& F : g.bfaces) {
    size_t f = size_t(F.face), in = size_t(F.cell), gh = size_t(F.cell - F.inward);
    FaceData x;
    for (int a = 0; a < 3; a++) { x.s[a] = m.s[F.dir][a][f]; x.x[a] = 0.5 * (m.c[a][in] + m.c[a][gh]); }
    x.dist = m.dist[in];
    bf.push_back(x);
  }
  qout.resize(g.bfaces.size());
  set_alpha(c.alpha_deg * M_PI / 180);
}

template <class T> void Solver<T>::set_alpha(double a) {
  alpha = a; S.dir = {T(std::cos(a)), T(0), T(std::sin(a))};
  set_vortex(vortex_cl);
}

// Outside state of each far-field face: free stream, plus in 2-D the velocity of a compressible point vortex
// of the present lift at the moment centre (Prandtl-Glauert form); density and pressure from constant total
// enthalpy and entropy.
template <class T> void Solver<T>::set_vortex(double cl) {
  vortex_cl = cl;
  double U = su.speed, ca = std::cos(alpha), sa = std::sin(alpha);
  double M2 = cs.incompressible ? 0 : su.mach * su.mach;
  double G = su.vortex ? 0.5 * U * cl * cs.area : 0;     // circulation; span is 1
  for (size_t b = 0; b < g.bfaces.size(); b++) {
    double u = U * ca, w_ = U * sa, rho = 1, dp = 0;
    if (G != 0 && g.bfaces[b].type == BC_FARFIELD) {
      double x = bf[b].x[0] - cs.moment_center[0], z = bf[b].x[2] - cs.moment_center[2];
      double r = std::sqrt(x * x + z * z), st = (z * ca - x * sa) / r;
      double vt = G * std::sqrt(1 - M2) / (2 * M_PI * r * (1 - M2 * st * st));
      u += vt * z / r; w_ -= vt * x / r;
      double du2 = U * U - u * u - w_ * w_;
      if (cs.incompressible) dp = 0.5 * du2;
      else { double lt = std::log1p(0.2 * du2); rho = std::exp(2.5 * lt); dp = std::expm1(3.5 * lt) / 1.4; }
    }
    qout[b] = {T(rho), T(u), T(0), T(w_), T(dp), P.k_inf, P.om_inf};
  }
}

template <class T> void Solver<T>::initialize() {
  Prim<T> f{T(1), S.speed * S.dir.x, T(0), S.speed * S.dir.z, T(0), P.k_inf, P.om_inf};
  for (size_t c = 0; c < size_t(g.total); c++) put(c, f);
}

template <class T> void Solver<T>::fill_ghosts() {
  parallel_range(g.ghost_dst.size(), [&](size_t b, size_t e) {
    for (int v = 0; v < 7; v++) for (size_t i = b; i < e; i++) q[v][size_t(g.ghost_dst[i])] = q[v][size_t(g.ghost_src[i])];
  });
  parallel_range(g.bfaces.size(), [&](size_t b, size_t e) {
    for (size_t i = b; i < e; i++) {
      const BFace& F = g.bfaces[i];
      Vec3<T> n = outward(F);
      bool open = F.type == BC_FARFIELD || F.type == BC_INFLOW_TOTAL || F.type == BC_OUTFLOW_PRESSURE;
      Prim<T> q1 = get(size_t(F.cell)), q2 = open ? q1 : get(size_t(F.cell + F.inward));
      T omw = T(0);
      if (F.type == BC_WALL) omw = omega_wall(viscosity(temperature(q1, P), P), q1.rho, dist[size_t(F.cell)]);
      put(size_t(F.cell - F.inward), ghost_state(F.type, q1, qout[i], n, omw, S, P));
      put(size_t(F.cell - 2 * F.inward), ghost_state(F.type, q2, qout[i], n, omw, S, P));
    }
  });
}

// Green-Gauss with distance-weighted face values. The cell's own value is subtracted first, so uniform
// flow gives exactly zero. Uses the face neighbours only: no edge or corner ghosts are needed.
template <class T> void Solver<T>::gradients() {
  each_row(3, [&](Row r) {
    const Block& B = g.blocks[size_t(r.b)];
    for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k));
      Prim<T> qc = get(c);
      T v0[6] = {qc.u, qc.v, qc.w, temperature(qc, P), qc.k, qc.om}, G[6][3] = {};
      for (int e = 0; e < ndir; e++) for (int sd = 0; sd < 2; sd++) {
        size_t st = size_t(B.stride(e)), nb = sd ? c + st : c - st, f = sd ? c + st : c;
        Prim<T> qn = get(nb);
        T v1[6] = {qn.u, qn.v, qn.w, temperature(qn, P), qn.k, qn.om};
        T wn = sd ? T(1) - w[e][f] : -w[e][f];           // weight of the neighbour, times the outward sign
        for (int v = 0; v < 6; v++) { T t = wn * (v1[v] - v0[v]); for (int x = 0; x < 3; x++) G[v][x] += t * s[e][x][f]; }
      }
      T iv = T(1) / vol[c];
      Vec3<T> o[6]; for (int v = 0; v < 6; v++) o[v] = {G[v][0] * iv, G[v][1] * iv, G[v][2] * iv};
      grad[c] = {o[0], o[1], o[2], o[3], o[4], o[5]};
    }
  });
}

template <class T> void Solver<T>::turbulence_points() {
  each_row(3, [&](Row r) {
    const Block& B = g.blocks[size_t(r.b)];
    for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k));
      Prim<T> qc = get(c);
      T mu = viscosity(temperature(qc, P), P);
      tp[c] = turb_point(qc, grad[c], mu, dist[c], P);
      mut[c] = tp[c].mut;
      src[c] = turb_source(tp[c], qc, grad[c], mu, dist[c], P);
    }
  });
  for (size_t i = 0; i < g.ghost_dst.size(); i++) {
    size_t a = size_t(g.ghost_dst[i]), b = size_t(g.ghost_src[i]);
    grad[a] = grad[b]; tp[a] = tp[b]; mut[a] = mut[b];
  }
  for (auto& F : g.bfaces) {
    size_t c = size_t(F.cell), a = size_t(F.cell - F.inward);
    tp[a] = tp[c]; mut[a] = F.type == BC_WALL ? -mut[c] : mut[c];
    grad[a] = F.type == BC_SYMMETRY || F.type == BC_SLIP_WALL ? reflect_grad(grad[c], outward(F)) : grad[c];
  }
}

// WALL and Symmetry-Y: first cell. SLIP_WALL: extrapolated linearly from two cells (curved walls).
template <class T> T Solver<T>::wall_pressure(const BFace& F) const {
  size_t c = size_t(F.cell); T p = q[4][c];
  if (F.type != BC_SLIP_WALL) return p;
  size_t f2 = size_t(F.side ? F.cell : F.cell + F.inward);
  T h = T(0.5) * face_geo(F.dir, size_t(F.face)).dn, h2 = face_geo(F.dir, f2).dn;
  return p + (p - q[4][c + size_t(F.inward)]) * h / h2;
}

template <class T> void Solver<T>::residual() {
  fill_ghosts(); gradients(); turbulence_points();
  // Start from minus the flux of the cell's own state through the closure defect, so uniform flow gives zero.
  each_row(3, [&](Row r) {
    const Block& B = g.blocks[size_t(r.b)];
    for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k));
      Flux5<T> z = physical_flux(get(c), Vec3<T>{defect[0][c], defect[1][c], defect[2][c]}, T(1), P);
      res[c] = {-z.c0, -z.mx, -z.my, -z.mz, -z.e};
      rest[c] = {-src[c].sk * vol[c], -src[c].som * vol[c]};
    }
  });
  for (int e = 0; e < ndir; e++) {
    auto viscous = [&](size_t l, size_t f, Flux5<T>& F, const FaceGeo& G) {
      FaceVisc<T> V = visc_state(e, l, f, G.d, G.n);
      Flux5<T> v = viscous_flux(V.q, V.g, G.n, G.area, V.mu, V.mut, P);
      F.c0 -= v.c0; F.mx -= v.mx; F.my -= v.my; F.mz -= v.mz; F.e -= v.e;
      ft[f] = turb_diffusive_flux(V.g, G.n, G.area, V.q, V.mu, V.mut, V.sigk, V.sigw, P);
    };
    each_row(e, [&](Row r) {
      const Block& B = g.blocks[size_t(r.b)];
      size_t st = size_t(B.stride(e));
      for (int i = 0; i < B.ni + (e == 0); i++) {
        size_t f = size_t(B.cell(i, r.j, r.k)), l = f - st;
        FaceGeo G = face_geo(e, f);
        T a[5], b[5];
        for (int v = 0; v < 5; v++) {
          a[v] = muscl(q[v][l - st], q[v][l], q[v][f], 1, P);
          b[v] = muscl(q[v][l], q[v][f], q[v][f + st], -1, P);
        }
        Prim<T> L{a[0], a[1], a[2], a[3], a[4], T(0), T(0)}, R{b[0], b[1], b[2], b[3], b[4], T(0), T(0)};
        if (!P.incompressible) {                         // positive density and pressure, else first order
          if (!(L.rho > T(0) && P.p_inf + L.dp > T(0))) L = get(l);
          if (!(R.rho > T(0) && P.p_inf + R.dp > T(0))) R = get(f);
        }
        Flux5<T> F = upwind_flux(L, R, G.n, G.area, P);
        md[e][f] = mass_flux(F, P);
        viscous(l, f, F, G);
        ff[f] = F;
      }
    });
    parallel_range(g.bfaces.size(), [&](size_t b, size_t en) {
      for (size_t i = b; i < en; i++) {
        const BFace& F = g.bfaces[i]; if (F.dir != e) continue;
        size_t f = size_t(F.face), c = size_t(F.cell), gh = size_t(F.cell - F.inward);
        FaceGeo G = face_geo(e, f);
        Flux5<T> X = boundary_convective(F.type, get(gh), wall_pressure(F), G.n, G.area, P);
        md[e][f] = mass_flux(X, P);
        viscous(F.side ? c : gh, f, X, G);
        ff[f] = X;
      }
    });
    // k and omega are advected as mdot (phi_upwind - phi_cell): the same at convergence, and exact for uniform flow.
    each_row(3, [&](Row r) {
      const Block& B = g.blocks[size_t(r.b)];
      size_t st = size_t(B.stride(e));
      for (int i = 0; i < B.ni; i++) {
        size_t c = size_t(B.cell(i, r.j, r.k)), h = c + st, l = c - st;
        const Flux5<T>&A = ff[c], &Z = ff[h];
        Flux5<T>& R = res[c];
        R.c0 += Z.c0 - A.c0; R.mx += Z.mx - A.mx; R.my += Z.my - A.my; R.mz += Z.mz - A.mz; R.e += Z.e - A.e;
        T mh = cfd_min(md[e][h], T(0)), ml = cfd_min(-md[e][c], T(0));
        rest[c].k += mh * (q[5][h] - q[5][c]) + ml * (q[5][l] - q[5][c]) - (ft[h].k - ft[c].k) * (P.sa ? q[0][c] : T(1));
        rest[c].om += mh * (q[6][h] - q[6][c]) + ml * (q[6][l] - q[6][c]) - (ft[h].om - ft[c].om);
      }
    });
  }
}

template <class T> void Solver<T>::time_step(double cfl) {
  T ic = T(1 / cfl);
  each_row(3, [&](Row r) {
    const Block& B = g.blocks[size_t(r.b)];
    for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k));
      Prim<T> qc = get(c); T lam = T(0);
      T nu = T(2) * (viscosity(temperature(qc, P), P) + mut[c]) / qc.rho * (P.incompressible ? T(1) : P.gamma / P.prandtl);
      for (int e = 0; e < ndir; e++) {
        size_t h = c + size_t(B.stride(e));
        Vec3<T> a{T(0.5) * (s[e][0][c] + s[e][0][h]), T(0.5) * (s[e][1][c] + s[e][1][h]), T(0.5) * (s[e][2][c] + s[e][2][h])};
        T A = cfd_sqrt(vdot(a, a));
        lam += spectral_radius(qc, Vec3<T>{a.x / A, a.y / A, a.z / A}, A, P) + nu * A * A / vol[c];
      }
      vdt[c] = lam * ic;
    }
  });
}

template <class T> void Solver<T>::jacobians() {
  for (int e = 0; e < ndir; e++) {
    if (al[e].empty()) { al[e].resize(size_t(g.total)); ar[e].resize(size_t(g.total)); }
    each_row(e, [&](Row r) {
      const Block& B = g.blocks[size_t(r.b)];
      size_t st = size_t(B.stride(e));
      for (int i = 0; i < B.ni + (e == 0); i++) {
        size_t f = size_t(B.cell(i, r.j, r.k)), l = f - st;
        FaceGeo G = face_geo(e, f);
        Prim<T> L = get(l), R = get(f), a = face_mean(L, R, w[e][f]);
        Mat5<T> M = roe_abs_matrix(L, R, G.n, G.area, P);
        T mt = cfd_max(w[e][f] * mut[l] + (T(1) - w[e][f]) * mut[f], T(0));
        Mat5<T> J = viscous_jacobian_thin(a, G.dn, G.n, G.area, viscosity(temperature(a, P), P), mt, P);
        al[e][f] = mat5_axpy(mat5_scale(mat5_axpy(flux_jacobian(L, G.n, G.area, P), T(1), M), T(0.5)), T(1), J);
        ar[e][f] = mat5_axpy(mat5_scale(mat5_axpy(flux_jacobian(R, G.n, G.area, P), T(-1), M), T(0.5)), T(-1), J);
      }
    });
  }
  // Boundary faces: the ghost of a closed boundary is a function of the interior cell, so its matrix is folded
  // into the interior one; the outside state of open boundaries is held fixed. The ghost matrix becomes zero.
  parallel_range(g.bfaces.size(), [&](size_t b, size_t en) {
    for (size_t i = b; i < en; i++) {
      const BFace& F = g.bfaces[i]; int e = F.dir;
      size_t f = size_t(F.face), c = size_t(F.cell);
      if (F.type == BC_WALL || F.type == BC_SYMMETRY || F.type == BC_SLIP_WALL) {
        FaceGeo G = face_geo(e, f);
        Prim<T> qf = get(c);
        T mu = viscosity(temperature(qf, P), P);
        if (F.type == BC_WALL) qf.u = qf.v = qf.w = T(0);
        Mat5<T> J = viscous_jacobian_thin(qf, G.dn, G.n, G.area, mu, F.type == BC_WALL ? T(0) : mut[c], P);
        Mat5<T> A = mat5_scale(times_one_minus_ghost(J, F.type, G.n), F.side ? T(1) : T(-1));
        A.a[1][4] += G.n.x * G.area; A.a[2][4] += G.n.y * G.area; A.a[3][4] += G.n.z * G.area;
        (F.side ? al : ar)[e][f] = A;
      }
      (F.side ? ar : al)[e][f] = mat5_zero<T>();
    }
  });
}

// Diagonal block of each cell, then block elimination along j. Lower block = -al[1][c], upper = ar[1][c+st].
template <class T> void Solver<T>::factor_lines() {
  if (cp.empty()) { cp.resize(size_t(g.total)); lu.resize(size_t(g.total)); }
  parallel_range(lines.size(), [&](size_t b, size_t en) {
    for (size_t li = b; li < en; li++) {
      Row r = lines[li]; const Block& B = g.blocks[size_t(r.b)];
      size_t st = size_t(B.stride(1));
      for (int j = 0; j < B.nj; j++) {
        size_t c = size_t(B.cell(r.j, j, r.k));
        Mat5<T> D = mat5_scale(cons_from_prim(get(c), P), vdt[c]);
        for (int e = 0; e < ndir; e++) { D = mat5_axpy(D, T(1), al[e][c + size_t(B.stride(e))]); D = mat5_axpy(D, T(-1), ar[e][c]); }
        if (j > 0) D = mat5_axpy(D, T(1), mat5_mul(al[1][c], cp[c - st]));
        lu[c] = lu5_factor(D);
        cp[c] = lu5_solve_mat(lu[c], ar[1][c + st]);
      }
    }
  }, 4);
}

// Red-black lines: one sweep solves all j-lines with i + k even (counted inside the block), then the odd ones,
// each with the newest values of the neighbour lines. Join ghosts are refreshed before each half sweep.
template <class T> void Solver<T>::solve_mean() {
  for (auto& v : dq) v = Vec5<T>{};
  std::vector<double> chg(lines.size(), 0), sum(lines.size(), 0);
  double prev = 0;
  linear_error = 1; sweeps_used = 0;
  for (int half = 0; half < 2 * sweeps; half++) {
    for (size_t i = 0; i < g.ghost_dst.size(); i++) dq[size_t(g.ghost_dst[i])] = dq[size_t(g.ghost_src[i])];
    parallel_range(lines.size(), [&](size_t b, size_t en) {
      for (size_t li = b; li < en; li++) {
        Row r = lines[li]; const Block& B = g.blocks[size_t(r.b)];
        if (((r.j + r.k) & 1) != (half & 1)) continue;
        size_t st = size_t(B.stride(1));
        thread_local std::vector<Vec5<T>> was; was.resize(size_t(B.nj));
        for (int j = 0; j < B.nj; j++) {
          size_t c = size_t(B.cell(r.j, j, r.k));
          was[size_t(j)] = dq[c];
          Vec5<T> h{{-res[c].c0, -res[c].mx, -res[c].my, -res[c].mz, -res[c].e}};
          auto sub = [&](const Mat5<T>& A, const Vec5<T>& x, T sg) {   // h -= sg A x
            for (int a = 0; a < 5; a++) { T t = T(0); for (int y = 0; y < 5; y++) t += A.a[a][y] * x.a[y]; h.a[a] -= sg * t; } };
          for (int e = 0; e < ndir; e++) if (e != 1) {
            size_t se = size_t(B.stride(e));
            sub(al[e][c], dq[c - se], T(-1)); sub(ar[e][c + se], dq[c + se], T(1));
          }
          sub(al[1][c], dq[c - st], T(-1));              // below: already eliminated, or a ghost
          if (j == B.nj - 1) sub(ar[1][c + st], dq[c + st], T(1));
          dq[c] = lu5_solve(lu[c], h);
        }
        for (int j = B.nj - 2; j >= 0; j--) {
          size_t c = size_t(B.cell(r.j, j, r.k));
          Vec5<T> x = mat5_vec(cp[c], dq[c + st]);
          for (int a = 0; a < 5; a++) dq[c].a[a] -= x.a[a];
        }
        double u = 0, t = 0;
        for (int j = 0; j < B.nj; j++) for (int a = 0; a < 5; a++) {
          double y = double(dq[size_t(B.cell(r.j, j, r.k))].a[a]), z = y - double(was[size_t(j)].a[a]);
          t += y * y; u += z * z;
        }
        chg[li] = u; sum[li] = t;
      }
    }, 4);
    if (!(half & 1)) continue;
    // Error left, from the change of this sweep and the rate at which the changes fall.
    double u = 0, t = 0; for (size_t i = 0; i < chg.size(); i++) { u += chg[i]; t += sum[i]; }
    u = std::sqrt(u); t = std::sqrt(t);
    sweeps_used = half / 2 + 1;
    if (t == 0) { linear_error = 0; break; }
    double rate = half > 1 && prev > 0 ? u / prev : 1;
    linear_error = rate < 1 ? u / t * rate / (1 - rate) : 1e30;
    prev = u;
    if (sweeps_used >= 3 && linear_error < 0.1) break;
  }
}

// k or omega by scalar j-line elimination, red-black between lines. Off-diagonals are never positive and the
// sinks are on the diagonal.
template <class T> void Solver<T>::solve_scalar(int v, Arr<T>& x) {
  for (auto& t : x) t = T(0);
  for (int half = 0; half < 2 * sweeps; half++) {
    for (size_t i = 0; i < g.ghost_dst.size(); i++) x[size_t(g.ghost_dst[i])] = x[size_t(g.ghost_src[i])];
    parallel_range(lines.size(), [&](size_t b, size_t en) {
      std::vector<T> C;
      for (size_t li = b; li < en; li++) {
        Row r = lines[li]; const Block& B = g.blocks[size_t(r.b)];
        if (((r.j + r.k) & 1) != (half & 1)) continue;
        size_t sj = size_t(B.stride(1));
        C.assign(size_t(B.nj), T(0));
        for (int j = 0; j < B.nj; j++) {
          size_t c = size_t(B.cell(r.j, j, r.k));
          T D = q[0][c] * vdt[c] + (v ? src[c].dom : src[c].dk) * vol[c];
          T h = -(v ? rest[c].om : rest[c].k), lo = T(0), up = T(0);
          T mu = viscosity(temperature(get(c), P), P);
          for (int e = 0; e < ndir; e++) for (int sd = 0; sd < 2; sd++) {
            size_t se = size_t(B.stride(e)), nb = sd ? c + se : c - se, f = sd ? c + se : c;
            T mout = sd ? md[e][f] : -md[e][f];
            T wn = sd ? T(1) - w[e][f] : w[e][f];
            T sg = v ? (T(1) - wn) * tp[c].sigw + wn * tp[nb].sigw : (T(1) - wn) * tp[c].sigk + wn * tp[nb].sigk;
            FaceGeo G = face_geo(e, f);
            // a = minus the off-diagonal entry: inflow plus diffusion
            T a = cfd_max(-mout, T(0)) + (P.sa && !v ? q[0][c] * sa_diffusion(mu / q[0][c], (T(1) - wn) * q[5][c] + wn * q[5][nb])
                                               : mu + sg * cfd_max((T(1) - wn) * mut[c] + wn * mut[nb], T(0))) * G.area / G.dn;
            D += a;
            int bt = btype[nb];
            if (bt == BC_WALL) D += a;                                        // ghost = 2 wall - cell
            else if (bt == BC_SYMMETRY || bt == BC_SLIP_WALL || bt == BC_OUTFLOW_PRESSURE) D -= a;   // ghost = cell
            else if (bt >= 0) {}                                              // ghost held fixed
            else if (e == 1 && !sd && j > 0) lo = -a;
            else if (e == 1 && sd && j < B.nj - 1) up = -a;
            else h += a * x[nb];
          }
          if (j) { D -= lo * C[size_t(j) - 1]; h -= lo * x[c - sj]; }
          C[size_t(j)] = up / D;
          x[c] = h / D;
        }
        for (int j = B.nj - 2; j >= 0; j--) { size_t c = size_t(B.cell(r.j, j, r.k)); x[c] -= C[size_t(j)] * x[c + sj]; }
      }
    }, 4);
  }
}

// Density and pressure change by at most 20% and the velocity by 0.3 of the local reference speed per
// iteration (one factor per cell); k and omega fall by at most 80% and stay positive.
// Omega grows at most five times: its cross diffusion source goes with 1/omega, so a cell with a very small omega (seen in the
// first wake cell of the M6 wing) would otherwise jump far past its steady value. No effect on a steady solution.
template <class T> void Solver<T>::update() {
  std::vector<long> cut(rows[3].size(), 0);
  parallel_range(rows[3].size(), [&](size_t b, size_t en) {
    for (size_t ri = b; ri < en; ri++) {
      Row r = rows[3][ri]; const Block& B = g.blocks[size_t(r.b)];
      for (int i = 0; i < B.ni; i++) {
        size_t c = size_t(B.cell(i, r.j, r.k));
        const Vec5<T>& x = dq[c]; Prim<T> v = get(c);
        T big;
        T dv = cfd_max(cfd_abs(x.a[1]), cfd_max(cfd_abs(x.a[2]), cfd_abs(x.a[3])));
        if (P.incompressible) big = cfd_max(cfd_abs(x.a[4]) / T(0.5), dv / T(0.3));
        else big = cfd_max(cfd_max(cfd_abs(x.a[0]) / (T(0.2) * v.rho), cfd_abs(x.a[4]) / (T(0.2) * (P.p_inf + v.dp))), dv / T(0.3));
        T fac = big > T(1) ? T(1) / big : T(1);
        if (!(big <= T(1))) cut[ri]++;                   // counts NaN as well
        if (!P.incompressible) v.rho += fac * x.a[0];
        v.u += fac * x.a[1]; if (!g.two_d) v.v += fac * x.a[2]; v.w += fac * x.a[3]; v.dp += fac * x.a[4];
        v.k = cfd_max(v.k + dk[c], cfd_max(T(0.2) * v.k, T(1e-6) * P.k_inf));
        v.om = cfd_max(cfd_min(v.om + dom[c], T(5) * v.om), cfd_max(T(0.2) * v.om, T(1e-6) * P.om_inf));
        put(c, v);
      }
    }
  }, 4);
  limited = 0; for (long n : cut) limited += n;
}

template <class T> bool Solver<T>::finite() const {
  std::atomic<bool> ok{true};
  each_row(3, [&](Row r) {
    const Block& B = g.blocks[size_t(r.b)];
    size_t c = size_t(B.cell(0, r.j, r.k));
    double t = 0;
    for (int i = 0; i < B.ni; i++) {
      for (int v = 0; v < 7; v++) t += double(q[v][c + size_t(i)]) * 0;
      if (!(q[0][c + size_t(i)] > T(0)) || (!P.incompressible && !(P.p_inf + q[4][c + size_t(i)] > T(0)))) t = NAN;
    }
    if (!(t == 0)) ok = false;
  });
  return ok;
}

template <class R, class F> static Norms rms_rows(size_t n, long cells, const std::vector<R>& rows, F f) {
  std::vector<Norms> part(n, Norms{});
  parallel_range(n, [&](size_t b, size_t e) { for (size_t i = b; i < e; i++) f(rows[i], part[i]); }, 4);
  Norms o{};
  for (auto& p : part) for (int v = 0; v < 5; v++) o.r[v] += p.r[v];
  for (double& v : o.r) v = std::sqrt(v / double(cells));
  return o;
}

template <class T> Norms Solver<T>::norms() const {
  return rms_rows(rows[3].size(), g.interior, rows[3], [&](Row r, Norms& p) {
    const Block& B = g.blocks[size_t(r.b)];
    for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k)); double v = 1.0 / double(vol[c]); auto sq = [&](T a) { return double(a) * v * double(a) * v; };
      p.r[0] += sq(res[c].c0); p.r[1] += sq(res[c].mx) + sq(res[c].my) + sq(res[c].mz); p.r[2] += sq(res[c].e);
      p.r[3] += sq(rest[c].k); p.r[4] += sq(rest[c].om);
    }
  });
}

// Each face flux is known to about eps times the size of its parts; the parts are summed without cancellation.
template <class T> Norms Solver<T>::roundoff_floor() const {
  double eps = std::numeric_limits<T>::epsilon();
  return rms_rows(rows[3].size(), g.interior, rows[3], [&](Row r, Norms& p) {
    const Block& B = g.blocks[size_t(r.b)];
    for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, r.j, r.k)); Prim<T> v = get(c);
      double V = std::sqrt(double(v.u * v.u + v.v * v.v + v.w * v.w)), rho = v.rho;
      double a = P.incompressible ? std::sqrt(V * V + su.beta) : std::sqrt(1.4 * (1 / 1.4 + double(v.dp)) / rho);
      double H = a * a / 0.4 + 0.5 * V * V, vis = double(viscosity(temperature(v, P), P)) + double(mut[c]), e[5] = {};
      for (int x = 0; x < ndir; x++) {
        FaceGeo G = face_geo(x, c);
        double A = G.area, D = vis * A / double(G.dn);
        e[0] += A * rho * V * (P.incompressible ? su.beta : 1); e[1] += A * rho * V * (V + a) + D * V;
        if (!P.incompressible) e[2] += A * rho * V * H + D * a * a / 0.4;
        e[3] += (P.sa ? 1.5 * A * (vis + rho * double(v.k)) / double(G.dn) : D) * double(v.k); e[4] += D * double(v.om);
      }
      e[3] += double(src[c].dk) * double(v.k) * double(vol[c]); e[4] += double(src[c].dom) * double(v.om) * double(vol[c]);
      for (int x = 0; x < 5; x++) { double t = 2 * eps * e[x] / double(vol[c]); p.r[x] += t * t; }
    }
  });
}

// Force of the fluid on the wall: pressure along the outward normal, minus the viscous flux leaving the fluid.
template <class T> std::vector<WallForce> Solver<T>::forces() const {
  std::vector<WallForce> o(g.patches.size(), WallForce{});
  for (size_t b = 0; b < g.bfaces.size(); b++) {
    const BFace& F = g.bfaces[b];
    if (F.type != BC_WALL) continue;
    size_t f = size_t(F.face), c = size_t(F.cell), gh = size_t(F.cell - F.inward);
    FaceGeo G = face_geo(F.dir, f);
    FaceVisc<T> V = visc_state(F.dir, F.side ? c : gh, f, G.d, G.n);
    Flux5<T> v = viscous_flux(V.q, V.g, G.n, G.area, V.mu, V.mut, P);
    double sg = F.side ? 1 : -1, pw = double(wall_pressure(F));
    double p[3], t[3] = {-sg * double(v.mx), -sg * double(v.my), -sg * double(v.mz)}, x[3];
    for (int a = 0; a < 3; a++) {
      p[a] = sg * pw * bf[b].s[a];
      x[a] = bf[b].x[a] - cs.moment_center[a];
    }
    WallForce& W = o[size_t(F.patch)];
    for (int a = 0; a < 3; a++) {
      int y = (a + 1) % 3, z = (a + 2) % 3;
      W.p[a] += p[a]; W.f[a] += t[a];
      W.mp[a] += x[y] * p[z] - x[z] * p[y]; W.mf[a] += x[y] * t[z] - x[z] * t[y];
    }
  }
  return o;
}

template <class T> WallPoint Solver<T>::wall_point(const BFace& F) const {
  size_t f = size_t(F.face), c = size_t(F.cell), gh = size_t(F.cell - F.inward);
  FaceGeo G = face_geo(F.dir, f);
  FaceVisc<T> V = visc_state(F.dir, F.side ? c : gh, f, G.d, G.n);
  Flux5<T> v = viscous_flux(V.q, V.g, G.n, T(1), V.mu, V.mut, P);
  double sg = F.side ? 1 : -1, t[3] = {-sg * double(v.mx), -sg * double(v.my), -sg * double(v.mz)};
  double n[3] = {double(G.n.x), double(G.n.y), double(G.n.z)}, tn = t[0] * n[0] + t[1] * n[1] + t[2] * n[2], a = 0;
  for (int i = 0; i < 3; i++) { t[i] -= tn * n[i]; a += t[i] * t[i]; }
  a = std::sqrt(a);
  double along = t[0] * std::cos(alpha) + t[2] * std::sin(alpha), Q = 0.5 * su.speed * su.speed, rho = double(V.q.rho);
  WallPoint o;
  const FaceData& X = bf[size_t(&F - g.bfaces.data())];   // F must be an entry of g.bfaces
  for (int i = 0; i < 3; i++) o.x[i] = X.x[i];
  o.cp = double(wall_pressure(F)) / Q; o.cf = (along < 0 ? -a : a) / Q;
  o.yplus = std::sqrt(a / rho) * X.dist * rho / double(V.mu);
  return o;
}

template struct Solver<float>;
template struct Solver<double>;
