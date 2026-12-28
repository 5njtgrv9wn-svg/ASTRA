// GPU loops. Each kernel is one loop of core/solver.cpp, or part of one; names in brackets.
// The build joins this file with the headers it needs; there is no other include path.
// Every kernel must pass the repeated full-size test of verify/test_gpu.mm: see the warning in
// physics/blocktri.h about kernels that hold many matrices.
using namespace metal;

typedef Prim<float> Pr;
typedef Vec3<float> V3;
typedef Mat5<float> M5;
typedef Vec5<float> V5;
typedef Grad<float> Gr;

#define ARGS constant GpuArg& A [[buffer(B_ARG)]], constant GpuConst& K [[buffer(B_CONST)]]
#define GEO device const float* geo [[buffer(B_GEO)]]
#define POS uint3 t [[thread_position_in_grid]]
#define CELL int i = int(t.x) + A.bi, j = int(t.y) + A.bj, k = int(t.z) + A.bk; int c = cell_index(A, i, j, k)

inline int cell_index(constant GpuArg& A, int i, int j, int k) { return A.off + (i + 2) + (A.ni + 4) * ((j + 2) + (A.nj + 4) * (k + 2)); }
inline int stride(constant GpuArg& A, int d) { return d == 0 ? 1 : d == 1 ? A.ni + 4 : (A.ni + 4) * (A.nj + 4); }
inline Pr get(device const float* q, int N, int c) {
  return Pr{q[c], q[N + c], q[2 * N + c], q[3 * N + c], q[4 * N + c], q[5 * N + c], q[6 * N + c]};
}
inline void put(device float* q, int N, int c, Pr v) {
  q[c] = v.rho; q[N + c] = v.u; q[2 * N + c] = v.v; q[3 * N + c] = v.w; q[4 * N + c] = v.dp; q[5 * N + c] = v.k; q[6 * N + c] = v.om;
}
struct FaceGeo { V3 n; float area; V3 d; float dn; };
inline FaceGeo face_geo(device const float* geo, int N, int e, int f) {
  V3 v = V3{geo[(GEO_S + 3 * e) * N + f], geo[(GEO_S + 3 * e + 1) * N + f], geo[(GEO_S + 3 * e + 2) * N + f]};
  FaceGeo r;
  r.area = sqrt(vdot(v, v));
  float s = 1.0f / r.area;
  r.n = V3{v.x * s, v.y * s, v.z * s};
  r.d = V3{geo[(GEO_D + 3 * e) * N + f], geo[(GEO_D + 3 * e + 1) * N + f], geo[(GEO_D + 3 * e + 2) * N + f]};
  r.dn = fabs(vdot(r.d, r.n));
  return r;
}
inline V3 outward(FaceGeo G, int side) { return side ? G.n : V3{-G.n.x, -G.n.y, -G.n.z}; }
inline bool closed(int type) { return type == CFD_WALL || type == CFD_SYMMETRY || type == CFD_SLIP; }

// ---- fill_ghosts ----
kernel void ghost_copy_q(ARGS, device float* q [[buffer(B_Q)]], device const int* dst [[buffer(B_DST)]],
                         device const int* src [[buffer(B_SRC)]], POS) {
  int n = int(t.x) + A.bi, a = dst[n], b = src[n];
  for (int v = 0; v < 7; v++) q[v * K.N + a] = q[v * K.N + b];
}
kernel void ghost_boundary_q(ARGS, GEO, device float* q [[buffer(B_Q)]], device const GpuFace* faces [[buffer(B_FACE)]],
                             device const Pr* qout [[buffer(B_QOUT)]], POS) {
  GpuFace F = faces[int(t.x) + A.bi];
  Params<float> P = K.P;
  Stream<float> S = K.S;
  int N = K.N;
  V3 n = outward(face_geo(geo, N, F.dir, F.face), F.side);
  bool open = F.type == CFD_FARFIELD || F.type == CFD_INFLOW || F.type == CFD_OUTFLOW;
  Pr q1 = get(q, N, F.cell), q2 = open ? q1 : get(q, N, F.cell + F.inward), qo = qout[F.out];
  float omw = 0.0f;
  if (F.type == CFD_WALL) omw = omega_wall(viscosity(temperature(q1, P), P), q1.rho, geo[GEO_DIST * N + F.cell]);
  put(q, N, F.cell - F.inward, ghost_state(F.type, q1, qo, n, omw, S, P));
  put(q, N, F.cell - 2 * F.inward, ghost_state(F.type, q2, qo, n, omw, S, P));
}

// ---- gradients, turbulence_points and the start values of residual ----
kernel void cell_gradients(ARGS, GEO, device const float* q [[buffer(B_Q)]], device Gr* grad [[buffer(B_GRAD)]],
                           device float* tv [[buffer(B_TV)]], device GpuFlux* res [[buffer(B_RES)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N;
  Pr qc = get(q, N, c);
  float temp = temperature(qc, P);
  float v0[6] = {qc.u, qc.v, qc.w, temp, qc.k, qc.om};
  float3 G[6] = {float3(0), float3(0), float3(0), float3(0), float3(0), float3(0)};
  for (int e = 0; e < K.ndir; e++)
    for (int sd = 0; sd < 2; sd++) {
      int st = stride(A, e), nb = sd ? c + st : c - st, f = sd ? c + st : c;
      Pr qn = get(q, N, nb);
      float v1[6] = {qn.u, qn.v, qn.w, temperature(qn, P), qn.k, qn.om};
      float w = geo[(GEO_W + e) * N + f], wn = sd ? 1.0f - w : -w;
      float3 s = float3(geo[(GEO_S + 3 * e) * N + f], geo[(GEO_S + 3 * e + 1) * N + f], geo[(GEO_S + 3 * e + 2) * N + f]);
      for (int v = 0; v < 6; v++) G[v] += (wn * (v1[v] - v0[v])) * s;
    }
  float vol = geo[GEO_VOL * N + c], iv = 1.0f / vol;
  for (int v = 0; v < 6; v++) G[v] *= iv;
  Gr g;
  g.u = V3{G[0].x, G[0].y, G[0].z}; g.v = V3{G[1].x, G[1].y, G[1].z}; g.w = V3{G[2].x, G[2].y, G[2].z};
  g.t = V3{G[3].x, G[3].y, G[3].z}; g.k = V3{G[4].x, G[4].y, G[4].z}; g.om = V3{G[5].x, G[5].y, G[5].z};
  grad[c] = g;
  float mu = viscosity(temp, P), dist = geo[GEO_DIST * N + c];
  SstPoint<float> s = turb_point(qc, g, mu, dist, P);
  SstSource<float> r = turb_source(s, qc, g, mu, dist, P);
  tv[TV_MUT * N + c] = s.mut; tv[TV_SIGK * N + c] = s.sigk; tv[TV_SIGW * N + c] = s.sigw;
  tv[TV_DK * N + c] = r.dk; tv[TV_DOM * N + c] = r.dom;
  Flux5<float> z = physical_flux(qc, V3{geo[GEO_DEF * N + c], geo[(GEO_DEF + 1) * N + c], geo[(GEO_DEF + 2) * N + c]}, 1.0f, P);
  GpuFlux o;
  o.f = Flux5<float>{-z.c0, -z.mx, -z.my, -z.mz, -z.e};
  o.t = Turb2<float>{-r.sk * vol, -r.som * vol};
  res[c] = o;
}
kernel void ghost_copy_grad(ARGS, device Gr* grad [[buffer(B_GRAD)]], device float* tv [[buffer(B_TV)]],
                            device const int* dst [[buffer(B_DST)]], device const int* src [[buffer(B_SRC)]], POS) {
  int n = int(t.x) + A.bi, a = dst[n], b = src[n];
  grad[a] = grad[b];
  for (int v = 0; v < 3; v++) tv[v * K.N + a] = tv[v * K.N + b];
}
kernel void ghost_boundary_grad(ARGS, GEO, device Gr* grad [[buffer(B_GRAD)]], device float* tv [[buffer(B_TV)]],
                                device const GpuFace* faces [[buffer(B_FACE)]], POS) {
  GpuFace F = faces[int(t.x) + A.bi];
  int N = K.N, c = F.cell, a = F.cell - F.inward;
  tv[TV_MUT * N + a] = F.type == CFD_WALL ? -tv[TV_MUT * N + c] : tv[TV_MUT * N + c];
  tv[TV_SIGK * N + a] = tv[TV_SIGK * N + c];
  tv[TV_SIGW * N + a] = tv[TV_SIGW * N + c];
  Gr g = grad[c];
  grad[a] = F.type == CFD_SYMMETRY || F.type == CFD_SLIP ? reflect_grad(g, outward(face_geo(geo, N, F.dir, F.face), F.side)) : g;
}

// ---- residual: fluxes of one direction, boundary fluxes, sums ----
inline GpuFlux with_viscous(Flux5<float> F, device const float* geo, device const float* q, device const Gr* grad,
                            device const float* tv, int N, int e, int l, int f, FaceGeo G, Params<float> P) {
  FaceVisc<float> V = face_viscous_state(get(q, N, l), get(q, N, f), Gr(grad[l]), Gr(grad[f]), geo[(GEO_W + e) * N + f], G.d, G.n,
                                         tv[TV_MUT * N + l], tv[TV_MUT * N + f], tv[TV_SIGK * N + l], tv[TV_SIGK * N + f],
                                         tv[TV_SIGW * N + l], tv[TV_SIGW * N + f], P);
  Flux5<float> v = viscous_flux(V.q, V.g, G.n, G.area, V.mu, V.mut, P);
  GpuFlux r;
  r.f = Flux5<float>{F.c0 - v.c0, F.mx - v.mx, F.my - v.my, F.mz - v.mz, F.e - v.e};
  r.t = turb_diffusive_flux(V.g, G.n, G.area, V.q, V.mu, V.mut, V.sigk, V.sigw, P);
  return r;
}
kernel void face_flux(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const Gr* grad [[buffer(B_GRAD)]],
                      device const float* tv [[buffer(B_TV)]], device GpuFlux* ff [[buffer(B_FF)]],
                      device float* md [[buffer(B_MD)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N, e = A.dir, f = c, st = stride(A, e), l = f - st;
  FaceGeo G = face_geo(geo, N, e, f);
  float a[5], b[5];
  for (int v = 0; v < 5; v++) {
    device const float* p = q + v * N;
    float m = p[l], h = p[f];
    a[v] = muscl(p[l - st], m, h, 1, P);
    b[v] = muscl(m, h, p[f + st], -1, P);
  }
  Pr L = Pr{a[0], a[1], a[2], a[3], a[4], 0.0f, 0.0f}, R = Pr{b[0], b[1], b[2], b[3], b[4], 0.0f, 0.0f};
  if (!P.incompressible) {
    if (!(L.rho > 0.0f && P.p_inf + L.dp > 0.0f)) L = get(q, N, l);
    if (!(R.rho > 0.0f && P.p_inf + R.dp > 0.0f)) R = get(q, N, f);
  }
  Flux5<float> F = upwind_flux(L, R, G.n, G.area, P);
  md[e * N + f] = mass_flux(F, P);
  ff[f] = with_viscous(F, geo, q, grad, tv, N, e, l, f, G, P);
}
kernel void boundary_flux(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const Gr* grad [[buffer(B_GRAD)]],
                          device const float* tv [[buffer(B_TV)]], device GpuFlux* ff [[buffer(B_FF)]],
                          device float* md [[buffer(B_MD)]], device const GpuFace* faces [[buffer(B_FACE)]], POS) {
  GpuFace B = faces[int(t.x) + A.bi];
  Params<float> P = K.P;
  int N = K.N, c = B.cell, gh = B.cell - B.inward;
  FaceGeo G = face_geo(geo, N, B.dir, B.face);
  float pw = q[4 * N + c];
  if (B.type == CFD_SLIP) {
    float h2 = face_geo(geo, N, B.dir, B.side ? c : c + B.inward).dn;
    pw += (pw - q[4 * N + c + B.inward]) * (0.5f * G.dn) / h2;
  }
  Flux5<float> X = boundary_convective(B.type, get(q, N, gh), pw, G.n, G.area, P);
  md[B.dir * N + B.face] = mass_flux(X, P);
  ff[B.face] = with_viscous(X, geo, q, grad, tv, N, B.dir, B.side ? c : gh, B.face, G, P);
}
kernel void sum_fluxes(ARGS, device const float* q [[buffer(B_Q)]], device const GpuFlux* ff [[buffer(B_FF)]],
                       device const float* md [[buffer(B_MD)]], device GpuFlux* res [[buffer(B_RES)]], POS) {
  CELL;
  int N = K.N, e = A.dir, st = stride(A, e), h = c + st, l = c - st;
  GpuFlux a = ff[c], z = ff[h], r = res[c];
  r.f.c0 += z.f.c0 - a.f.c0; r.f.mx += z.f.mx - a.f.mx; r.f.my += z.f.my - a.f.my; r.f.mz += z.f.mz - a.f.mz; r.f.e += z.f.e - a.f.e;
  float mh = min(md[e * N + h], 0.0f), ml = min(-md[e * N + c], 0.0f);
  device const float *k0 = q + 5 * N, *w0 = q + 6 * N;
  r.t.k += mh * (k0[h] - k0[c]) + ml * (k0[l] - k0[c]) - (z.t.k - a.t.k) * (K.P.sa ? q[c] : 1.0f);
  r.t.om += mh * (w0[h] - w0[c]) + ml * (w0[l] - w0[c]) - (z.t.om - a.t.om);
  res[c] = r;
}
// [norms] Sum over one row of cells; the CPU adds the rows in double.
kernel void row_norms(ARGS, GEO, device const GpuFlux* res [[buffer(B_RES)]], device V5* out [[buffer(B_NORM)]], POS) {
  int j = int(t.x) + A.bi, k = int(t.y) + A.bj;
  V5 s = V5{{0, 0, 0, 0, 0}};
  for (int i = 0; i < A.ni; i++) {
    int c = cell_index(A, i, j, k);
    float iv = 1.0f / geo[GEO_VOL * K.N + c];
    GpuFlux r = res[c];
    float a = r.f.c0 * iv, x = r.f.mx * iv, y = r.f.my * iv, z = r.f.mz * iv, e = r.f.e * iv, p = r.t.k * iv, w = r.t.om * iv;
    s.a[0] += a * a; s.a[1] += x * x + y * y + z * z; s.a[2] += e * e; s.a[3] += p * p; s.a[4] += w * w;
  }
  out[A.first + j + A.nj * k] = s;
}

// [roundoff_floor] The same sums for the residual that rounding alone would leave.
kernel void row_floor(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const float* tv [[buffer(B_TV)]],
                      device V5* out [[buffer(B_NORM)]], POS) {
  int j = int(t.x) + A.bi, k = int(t.y) + A.bj, N = K.N;
  Params<float> P = K.P;
  V5 s = V5{{0, 0, 0, 0, 0}};
  for (int i = 0; i < A.ni; i++) {
    int c = cell_index(A, i, j, k);
    Pr v = get(q, N, c);
    float V = sqrt(v.u * v.u + v.v * v.v + v.w * v.w), rho = v.rho, vol = geo[GEO_VOL * N + c];
    float a = P.incompressible ? sqrt(V * V + P.beta) : sqrt(P.gamma * (P.p_inf + v.dp) / rho);
    float H = a * a / 0.4f + 0.5f * V * V, vis = viscosity(temperature(v, P), P) + tv[TV_MUT * N + c], e[5] = {0, 0, 0, 0, 0};
    for (int x = 0; x < K.ndir; x++) {
      FaceGeo G = face_geo(geo, N, x, c);
      float Ar = G.area, D = vis * Ar / G.dn;
      e[0] += Ar * rho * V * (P.incompressible ? P.beta : 1.0f);
      e[1] += Ar * rho * V * (V + a) + D * V;
      if (!P.incompressible) e[2] += Ar * rho * V * H + D * a * a / 0.4f;
      e[3] += (P.sa ? 1.5f * Ar * (vis + rho * v.k) / G.dn : D) * v.k;
      e[4] += D * v.om;
    }
    e[3] += tv[TV_DK * N + c] * v.k * vol; e[4] += tv[TV_DOM * N + c] * v.om * vol;
    for (int x = 0; x < 5; x++) { float z = 2.0f * 1.1920929e-7f * e[x] / vol; s.a[x] += z * z; }
  }
  out[A.first + j + A.nj * k] = s;
}

// ---- save, time_step ----
kernel void save_state(ARGS, device const float* q [[buffer(B_Q)]], device float* o [[buffer(B_QOLD)]], POS) {
  int n = int(t.x) + A.bi;
  for (int v = 0; v < 7; v++) o[v * K.N + n] = q[v * K.N + n];
}
kernel void time_step(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const float* tv [[buffer(B_TV)]],
                      device float* vdt [[buffer(B_VDT)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N;
  Pr qc = get(q, N, c);
  float lam = 0.0f, vol = geo[GEO_VOL * N + c];
  float nu = 2.0f * (viscosity(temperature(qc, P), P) + tv[TV_MUT * N + c]) / qc.rho * (P.incompressible ? 1.0f : P.gamma / P.prandtl);
  for (int e = 0; e < K.ndir; e++) {
    int h = c + stride(A, e);
    device const float *x = geo + (GEO_S + 3 * e) * N, *y = x + N, *z = y + N;
    V3 a = V3{0.5f * (x[c] + x[h]), 0.5f * (y[c] + y[h]), 0.5f * (z[c] + z[h])};
    float S = sqrt(vdot(a, a));
    lam += spectral_radius(qc, V3{a.x / S, a.y / S, a.z / S}, S, P) + nu * S * S / vol;
  }
  vdt[c] = lam * K.inv_cfl;
}

// ---- jacobians: only the blocks of the j-lines are stored ----
// Part of face (e, f) that belongs to the diagonal of the cell on its low (side 1) or high side (side 0).
inline M5 diagonal_part(device const float* geo, device const float* q, device const float* tv, int N, int e, int f, int l,
                        int side, int type, Params<float> P) {
  FaceGeo G = face_geo(geo, N, e, f);
  if (closed(type)) {
    int c = side ? l : f;
    Pr qf = get(q, N, c);
    float mu = viscosity(temperature(qf, P), P);
    if (type == CFD_WALL) { qf.u = 0.0f; qf.v = 0.0f; qf.w = 0.0f; }
    M5 D = times_one_minus_ghost(viscous_jacobian_thin(qf, G.dn, G.n, G.area, mu, type == CFD_WALL ? 0.0f : tv[TV_MUT * N + c], P), type, G.n);
    float s = side ? 1.0f : -1.0f;       // the CPU subtracts the matrix of a low face
    D.a[1][4] += s * G.n.x * G.area; D.a[2][4] += s * G.n.y * G.area; D.a[3][4] += s * G.n.z * G.area;
    return D;
  }
  Pr L = get(q, N, l), R = get(q, N, f);
  float w = geo[(GEO_W + e) * N + f];
  Pr a = face_mean(L, R, w);
  float mt = max(w * tv[TV_MUT * N + l] + (1.0f - w) * tv[TV_MUT * N + f], 0.0f);
  M5 D = roe_abs_matrix(L, R, G.n, G.area, P);
  D = mat5_axpy(D, side ? 1.0f : -1.0f, flux_jacobian(side ? L : R, G.n, G.area, P));
  D = mat5_scale(D, 0.5f);
  return mat5_axpy(D, 1.0f, viscous_jacobian_thin(a, G.dn, G.n, G.area, viscosity(temperature(a, P), P), mt, P));
}
kernel void diagonal_block(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const float* tv [[buffer(B_TV)]],
                           device const float* vdt [[buffer(B_VDT)]], device const char* btype [[buffer(B_BTYPE)]],
                           device M5* dinv [[buffer(B_DINV)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N;
  M5 D = mat5_scale(cons_from_prim(get(q, N, c), P), float(vdt[c]));
  for (int e = 0; e < K.ndir; e++) {
    int st = stride(A, e);
    D = mat5_axpy(D, 1.0f, diagonal_part(geo, q, tv, N, e, c + st, c, 1, btype[c + st], P));
    D = mat5_axpy(D, 1.0f, diagonal_part(geo, q, tv, N, e, c, c - st, 0, btype[c - st], P));
  }
  dinv[c] = D;
}
// al of the low j-face and ar of the high j-face; zero at boundaries.
kernel void line_blocks(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const float* tv [[buffer(B_TV)]],
                        device const char* btype [[buffer(B_BTYPE)]], device M5* lo [[buffer(B_LO)]],
                        device M5* up [[buffer(B_CP)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N, st = stride(A, 1);
  for (int side = 0; side < 2; side++) {
    int f = side ? c + st : c, l = f - st;
    M5 D = mat5_zero<float>();
    if (btype[side ? f : l] < 0) {
      FaceGeo G = face_geo(geo, N, 1, f);
      Pr L = get(q, N, l), R = get(q, N, f);
      float w = geo[(GEO_W + 1) * N + f];
      Pr a = face_mean(L, R, w);
      float mt = max(w * tv[TV_MUT * N + l] + (1.0f - w) * tv[TV_MUT * N + f], 0.0f), s = side ? -1.0f : 1.0f;
      D = mat5_scale(roe_abs_matrix(L, R, G.n, G.area, P), s);
      D = mat5_axpy(D, 1.0f, flux_jacobian(side ? R : L, G.n, G.area, P));
      D = mat5_scale(D, 0.5f);
      D = mat5_axpy(D, s, viscous_jacobian_thin(a, G.dn, G.n, G.area, viscosity(temperature(a, P), P), mt, P));
    }
    if (side) up[c] = D; else lo[c] = D;
  }
}

// ---- factor_lines ----
// In: D, lo = al of the low face, up = ar of the high face. Out: inverse pivot, C = inv * up, L = inv * lo.
kernel void factor_line(ARGS, device M5* dinv [[buffer(B_DINV)]], device M5* cp [[buffer(B_CP)]], device M5* lo [[buffer(B_LO)]], POS) {
  int c = cell_index(A, int(t.x) + A.bi, 0, int(t.y) + A.bj), st = stride(A, 1);
  M5 C = mat5_zero<float>();
  for (int j = 0; j < A.nj; j++, c += st) {
    M5 D = dinv[c];
    if (j > 0)
      for (int a = 0; a < 5; a++)
        for (int b = 0; b < 5; b++) {
          float l = lo[c].a[a][b];
          for (int x = 0; x < 5; x++) D.a[a][x] += l * C.a[b][x];
        }
    D = mat5_invert_in_place(D);
    dinv[c] = D;
    C = mat5_mul(D, M5(cp[c]));
    cp[c] = C;
    lo[c] = mat5_mul(D, M5(lo[c]));
  }
}

// ---- solve_mean ---- red-black lines; half sweep h solves the lines with (i + k + h) even.
// A.dir = h & 1, plus 2 if dq is still zero everywhere. Once the sweeps have converged, the remaining
// ones are dispatched with zero threads, and the kernels test C.done as well.
#define CONTROL device const GpuControl& C [[buffer(B_CTL)]]
#define LINE int kk = int(t.y) + A.bj, ii = 2 * (int(t.x) + A.bi) + ((kk + A.dir) & 1)

kernel void zero_updates(ARGS, device V5* dq [[buffer(B_DQ)]], POS) { dq[int(t.x) + A.bi] = V5{{0, 0, 0, 0, 0}}; }
kernel void sweep_begin(ARGS, device GpuControl& C [[buffer(B_CTL)]], device uint* live [[buffer(B_INDIRECT)]],
                        device const uint* full [[buffer(B_FULL)]], POS) {
  C.prev = 0.0f; C.error = 1.0f; C.done = 0; C.used = 0;
  for (int n = 0; n < 3 * K.dispatches; n++) live[n] = full[n];
}
kernel void ghost_copy_dq(ARGS, CONTROL, device V5* dq [[buffer(B_DQ)]], device const int* dst [[buffer(B_DST)]],
                          device const int* src [[buffer(B_SRC)]], POS) {
  int n = int(t.x) + A.bi;
  if (C.done || n >= A.ni) return;
  dq[dst[n]] = dq[src[n]];
}
// inv * (-res - couplings along i and k)
kernel void sweep_rhs(ARGS, CONTROL, GEO, device const float* q [[buffer(B_Q)]], device const float* tv [[buffer(B_TV)]],
                      device const GpuFlux* res [[buffer(B_RES)]], device const char* btype [[buffer(B_BTYPE)]],
                      device const M5* dinv [[buffer(B_DINV)]], device const V5* dq [[buffer(B_DQ)]],
                      device V5* work [[buffer(B_WORK)]], POS) {
  int j = int(t.y) + A.bj, k = int(t.z) + A.bk, i = 2 * (int(t.x) + A.bi) + ((k + A.dir) & 1);
  if (C.done || i >= A.ni) return;
  int c = cell_index(A, i, j, k), N = K.N;
  Params<float> P = K.P;
  Flux5<float> r = res[c].f;
  V5 h = V5{{-r.c0, -r.mx, -r.my, -r.mz, -r.e}};
  if (!(A.dir & 2)) {
    Pr qc = get(q, N, c);
    float mc = tv[TV_MUT * N + c];
    for (int e = 0; e < K.ndir; e += 2)
      for (int side = 0; side < 2; side++) {
        int st = stride(A, e), nb = side ? c + st : c - st, f = side ? nb : c;
        if (btype[nb] >= 0) continue;
        FaceGeo G = face_geo(geo, N, e, f);
        Pr qn = get(q, N, nb);
        float w = geo[(GEO_W + e) * N + f], mn = tv[TV_MUT * N + nb];
        float mt = max(side ? w * mc + (1.0f - w) * mn : w * mn + (1.0f - w) * mc, 0.0f), s = side ? -1.0f : 1.0f;
        V5 y = face_matrix_times(side ? 0 : 1, side ? qc : qn, side ? qn : qc, w, G.n, G.area, G.dn, mt, V5(dq[nb]), P);
        for (int a = 0; a < 5; a++) h.a[a] += s * y.a[a];
      }
  }
  work[c] = mat5_vec(M5(dinv[c]), h);
}
// Forward and backward along j. Beyond the ends stands the value of the ghost, which matters at
// block joins only: at boundaries L and C are zero there.
kernel void sweep_line(ARGS, CONTROL, device const M5* cp [[buffer(B_CP)]], device const M5* lo [[buffer(B_LO)]],
                       device V5* dq [[buffer(B_DQ)]], device V5* work [[buffer(B_WORK)]], device GpuPair* sums [[buffer(B_LINE)]], POS) {
  LINE;
  if (C.done || ii >= A.ni) return;
  int c = cell_index(A, ii, 0, kk), st = stride(A, 1);
  V5 x = dq[c - st];
  for (int j = 0; j < A.nj; j++, c += st) {
    V5 y = mat5_vec(M5(lo[c]), x), g = work[c];
    for (int a = 0; a < 5; a++) x.a[a] = g.a[a] + y.a[a];
    work[c] = x;
  }
  x = dq[c];
  float change = 0.0f, size = 0.0f;
  for (int j = A.nj - 1; j >= 0; j--) {
    c -= st;
    V5 y = mat5_vec(M5(cp[c]), x), g = work[c], old = dq[c];
    for (int a = 0; a < 5; a++) {
      x.a[a] = g.a[a] - y.a[a];
      float z = x.a[a] - old.a[a];
      size += x.a[a] * x.a[a];
      change += z * z;
    }
    dq[c] = x;
  }
  sums[A.first + ii + A.ni * kk] = GpuPair{change, size};
}
kernel void sweep_sums(ARGS, CONTROL, device const GpuPair* sums [[buffer(B_LINE)]], device GpuPair* part [[buffer(B_PART)]], POS) {
  int m = int(t.x) + A.bi, b = 64 * m, e = min(b + 64, K.lines);
  if (C.done || b >= K.lines) return;
  float2 s = float2(0.0f);
  for (int n = b; n < e; n++) s += float2(sums[n].k, sums[n].om);
  part[m] = GpuPair{s.x, s.y};
}
// The stopping rule of solve_mean. A.dir: number of this sweep, from 1.
kernel void sweep_control(ARGS, device const GpuPair* part [[buffer(B_PART)]], device GpuControl& C [[buffer(B_CTL)]],
                          device uint* live [[buffer(B_INDIRECT)]], POS) {
  if (C.done || t.x > 0) return;
  float2 s = float2(0.0f);
  for (int m = 0; m < (K.lines + 63) / 64; m++) s += float2(part[m].k, part[m].om);
  float u = sqrt(s.x), size = sqrt(s.y), rate = A.dir > 1 && C.prev > 0.0f ? u / C.prev : 1.0f;
  C.used = A.dir;
  C.total += 1;
  C.prev = u;
  C.error = size == 0.0f ? 0.0f : rate < 1.0f ? u / size * rate / (1.0f - rate) : 1e30f;
  if (size == 0.0f || (A.dir >= 3 && C.error < 0.1f)) {
    C.done = 1;
    for (int n = 0; n < K.dispatches; n++) live[3 * n] = 0;
  }
}

// ---- solve_scalar, k and omega together, red-black ----
kernel void zero_scalars(ARGS, device GpuPair* x [[buffer(B_X)]], POS) { x[int(t.x) + A.bi] = GpuPair{0.0f, 0.0f}; }
kernel void ghost_copy_x(ARGS, device GpuPair* x [[buffer(B_X)]], device const int* dst [[buffer(B_DST)]],
                         device const int* src [[buffer(B_SRC)]], POS) {
  int n = int(t.x) + A.bi;
  x[dst[n]] = x[src[n]];
}
kernel void scalar_coefficients(ARGS, GEO, device const float* q [[buffer(B_Q)]], device const float* tv [[buffer(B_TV)]],
                                device const float* md [[buffer(B_MD)]], device const float* vdt [[buffer(B_VDT)]],
                                device const char* btype [[buffer(B_BTYPE)]], device GpuScalar* sc [[buffer(B_SC)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N;
  float vol = geo[GEO_VOL * N + c], mu = viscosity(temperature(get(q, N, c), P), P), rv = q[c] * vdt[c];
  float mc = tv[TV_MUT * N + c], sk = tv[TV_SIGK * N + c], sw = tv[TV_SIGW * N + c];
  float2 D = float2(rv + tv[TV_DK * N + c] * vol, rv + tv[TV_DOM * N + c] * vol), off[6];
  for (int m = 0; m < 6; m++) off[m] = float2(0.0f);
  for (int e = 0; e < K.ndir; e++)
    for (int sd = 0; sd < 2; sd++) {
      int st = stride(A, e), nb = sd ? c + st : c - st, f = sd ? nb : c;
      float m = md[e * N + f], mout = sd ? m : -m, w = geo[(GEO_W + e) * N + f], wn = sd ? 1.0f - w : w;
      FaceGeo G = face_geo(geo, N, e, f);
      float mt = max((1.0f - wn) * mc + wn * tv[TV_MUT * N + nb], 0.0f), in = max(-mout, 0.0f);
      float2 sg = float2((1.0f - wn) * sk + wn * tv[TV_SIGK * N + nb], (1.0f - wn) * sw + wn * tv[TV_SIGW * N + nb]);
      float2 a = in + (mu + sg * mt) * G.area / G.dn;
      if (P.sa) a.x = in + q[c] * sa_diffusion(mu / q[c], (1.0f - wn) * q[5 * N + c] + wn * q[5 * N + nb]) * G.area / G.dn;
      int bt = btype[nb];
      D += a;
      if (bt == CFD_WALL) D += a;
      else if (bt == CFD_SYMMETRY || bt == CFD_SLIP || bt == CFD_OUTFLOW) D -= a;
      else if (bt < 0) off[2 * e + sd] = a;
    }
  GpuScalar o;
  o.inv = GpuPair{D.x, D.y};             // inverted by scalar_factor
  o.im = GpuPair{off[0].x, off[0].y}; o.ip = GpuPair{off[1].x, off[1].y};
  o.lo = GpuPair{off[2].x, off[2].y}; o.c = GpuPair{off[3].x, off[3].y};
  o.km = GpuPair{off[4].x, off[4].y}; o.kp = GpuPair{off[5].x, off[5].y};
  sc[c] = o;
}
// Matrix rows: D x - lo x(j-1) - up x(j+1). Out: inverse pivot, c = up * inv.
kernel void scalar_factor(ARGS, device GpuScalar* sc [[buffer(B_SC)]], POS) {
  int c = cell_index(A, int(t.x) + A.bi, 0, int(t.y) + A.bj), st = stride(A, 1);
  float2 C = float2(0.0f);
  for (int j = 0; j < A.nj; j++, c += st) {
    float2 D = float2(sc[c].inv.k, sc[c].inv.om), lo = float2(sc[c].lo.k, sc[c].lo.om), up = float2(sc[c].c.k, sc[c].c.om);
    if (j > 0) D -= lo * C;
    D = 1.0f / D;
    C = up * D;
    sc[c].inv = GpuPair{D.x, D.y};
    sc[c].c = GpuPair{C.x, C.y};
  }
}
kernel void scalar_sweep(ARGS, device const GpuFlux* res [[buffer(B_RES)]], device const GpuScalar* sc [[buffer(B_SC)]],
                         device GpuPair* x [[buffer(B_X)]], POS) {
  LINE;
  if (ii >= A.ni) return;
  int c = cell_index(A, ii, 0, kk), st = stride(A, 1), sk = stride(A, 2);
  float2 d = float2(x[c - st].k, x[c - st].om);
  for (int j = 0; j < A.nj; j++, c += st) {
    GpuScalar s = sc[c];
    GpuPair a = x[c - 1], b = x[c + 1];
    float2 h = float2(-res[c].t.k, -res[c].t.om);
    h += float2(s.im.k * a.k, s.im.om * a.om) + float2(s.ip.k * b.k, s.ip.om * b.om);
    if (K.ndir == 3) {
      a = x[c - sk]; b = x[c + sk];
      h += float2(s.km.k * a.k, s.km.om * a.om) + float2(s.kp.k * b.k, s.kp.om * b.om);
    }
    d = (h + float2(s.lo.k, s.lo.om) * d) * float2(s.inv.k, s.inv.om);
    x[c] = GpuPair{d.x, d.y};
  }
  d = float2(x[c].k, x[c].om);
  for (int j = A.nj - 1; j >= 0; j--) {
    c -= st;
    GpuPair s = sc[c].c, y = x[c];
    d = float2(y.k, y.om) + float2(s.k, s.om) * d;
    x[c] = GpuPair{d.x, d.y};
  }
}

// ---- update ---- counts[0]: cells whose update was cut; counts[1]: cells with unusable values [finite]
kernel void update_state(ARGS, device float* q [[buffer(B_Q)]], device const V5* dq [[buffer(B_DQ)]],
                         device const GpuPair* xt [[buffer(B_X)]], device atomic_uint* counts [[buffer(B_COUNT)]], POS) {
  CELL;
  Params<float> P = K.P;
  int N = K.N;
  V5 x = dq[c];
  Pr v = get(q, N, c);
  float big, dv = max(fabs(x.a[1]), max(fabs(x.a[2]), fabs(x.a[3])));
  if (P.incompressible) big = max(fabs(x.a[4]) / 0.5f, dv / 0.3f);
  else big = max(max(fabs(x.a[0]) / (0.2f * v.rho), fabs(x.a[4]) / (0.2f * (P.p_inf + v.dp))), dv / 0.3f);
  float fac = big > 1.0f ? 1.0f / big : 1.0f;
  if (!(big <= 1.0f)) atomic_fetch_add_explicit(&counts[0], 1, memory_order_relaxed);
  if (!P.incompressible) v.rho += fac * x.a[0];
  v.u += fac * x.a[1];
  if (!K.two_d) v.v += fac * x.a[2];
  v.w += fac * x.a[3];
  v.dp += fac * x.a[4];
  v.k = max(v.k + xt[c].k, max(0.2f * v.k, 1e-6f * P.k_inf));
  v.om = max(min(v.om + xt[c].om, 5.0f * v.om), max(0.2f * v.om, 1e-6f * P.om_inf));
  put(q, N, c, v);
  float s = (v.rho + v.u + v.v + v.w + v.dp + v.k + v.om) * 0.0f;
  bool ok = s == 0.0f && v.rho > 0.0f && (P.incompressible || P.p_inf + v.dp > 0.0f);
  if (!ok) atomic_fetch_add_explicit(&counts[1], 1, memory_order_relaxed);
}
