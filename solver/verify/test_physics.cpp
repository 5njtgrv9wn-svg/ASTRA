// Tests of the point functions in physics/, in double and float.
#include <algorithm>
#include <cstdio>
#include <cstring>
#include "physics_inputs.h"

static int failures = 0;
static const char* prec = "";
static void check(const char* name, double err, double tol) {
  bool ok = err <= tol;  // false for NaN
  if (!ok) failures++;
  printf("%-4s %-6s %-58s %9.2e  limit %.0e\n", ok ? "ok" : "FAIL", prec, name, err, tol);
}
// Largest value, but a NaN stays visible.
static void worst(double& w, double e) { if (!(e <= w)) w = e; }

template <class T> Vec5<double> vec(Flux5<T> f) { return {{double(f.c0), double(f.mx), double(f.my), double(f.mz), double(f.e)}}; }
template <class T> Mat5<double> dbl(Mat5<T> m) {
  Mat5<double> r;
  for (int i = 0; i < 25; i++) r.a[i / 5][i % 5] = m.a[i / 5][i % 5];
  return r;
}
static Vec5<double> prim5(Prim<double> q) { return {{q.rho, q.u, q.v, q.w, q.dp}}; }
static Prim<double> bump(Prim<double> q, int j, double h) {
  double* p[5] = {&q.rho, &q.u, &q.v, &q.w, &q.dp};
  *p[j] += h;
  return q;
}
static double maxabs(Vec5<double> a) { double m = 0; for (double x : a.a) m = std::fmax(m, std::fabs(x)); return m; }
static double maxabs(Mat5<double> a) { double m = 0; for (auto& r : a.a) for (double x : r) m = std::fmax(m, std::fabs(x)); return m; }
static double diff(Vec5<double> a, Vec5<double> b, double s = 1) {
  double m = 0;
  for (int i = 0; i < 5; i++) worst(m, std::fabs(a.a[i] - s * b.a[i]));
  return m;
}
static double diff(Mat5<double> a, Mat5<double> b) {
  double m = 0;
  for (int i = 0; i < 25; i++) worst(m, std::fabs(a.a[i / 5][i % 5] - b.a[i / 5][i % 5]));
  return m;
}

// ---- Independent references, double ----
static Vec5<double> ref_flux(Prim<double> q, Vec3<double> n, double area, Params<double> P) {
  double V[3] = {q.u, q.v, q.w}, N[3] = {n.x, n.y, n.z}, un = 0, v2 = 0;
  for (int i = 0; i < 3; i++) un += V[i] * N[i], v2 += V[i] * V[i];
  Vec5<double> f{};
  if (P.incompressible) {
    f.a[0] = P.beta * un * area;
    for (int i = 0; i < 3; i++) f.a[i + 1] = (V[i] * un + q.dp * N[i]) * area;
  } else {
    double p = P.p_inf + q.dp, E = p / (P.gamma - 1) + q.rho * v2 / 2;
    f.a[0] = q.rho * un * area;
    for (int i = 0; i < 3; i++) f.a[i + 1] = (q.rho * V[i] * un + q.dp * N[i]) * area;
    f.a[4] = (E + p) * un * area;
  }
  return f;
}
// Wave speeds at the textbook Roe state (H averaged directly), for unit area.
static void ref_speeds(Prim<double> L, Prim<double> R, Vec3<double> n, Params<double> P, double* lam) {
  double un, c;
  if (P.incompressible) {
    un = ((L.u + R.u) * n.x + (L.v + R.v) * n.y + (L.w + R.w) * n.z) / 2;
    c = std::sqrt(un * un + P.beta);
  } else {
    auto H = [&](Prim<double> q) { return P.gamma / (P.gamma - 1) * (P.p_inf + q.dp) / q.rho + (q.u * q.u + q.v * q.v + q.w * q.w) / 2; };
    double a = std::sqrt(L.rho), b = std::sqrt(R.rho), s = a + b;
    double u = (a * L.u + b * R.u) / s, v = (a * L.v + b * R.v) / s, w = (a * L.w + b * R.w) / s;
    double h = (a * H(L) + b * H(R)) / s;
    c = std::sqrt((P.gamma - 1) * (h - (u * u + v * v + w * w) / 2));
    un = u * n.x + v * n.y + w * n.z;
  }
  lam[0] = lam[1] = un;
  lam[2] = P.incompressible ? 0 : un;  // the unused slot has eigenvalue 0
  double delta = P.entropy_fix * (std::fabs(un) + c);
  lam[3] = un - c;
  lam[4] = un + c;
  for (int i = 0; i < 5; i++) {
    lam[i] = std::fabs(lam[i]);
    if (i >= 3 && lam[i] < delta) lam[i] = (lam[i] * lam[i] / delta + delta) / 2;
  }
}
static Mat5<double> cons_form(Mat5<double> M, Prim<double> q, Params<double> P) {
  return mat5_mul(M, mat5_inverse(cons_from_prim(q, P)));
}

template <class T> void test_convective(bool inc) {
  const bool isd = sizeof(T) == 8;
  const double eps = isd ? 1e-13 : 5e-6;
  const char* tag = inc ? "incompressible" : "compressible";
  char nm[128];
  auto name = [&](const char* s) { snprintf(nm, sizeof nm, "%s: %s", tag, s); return nm; };
  Rng r(inc ? 11 : 12);
  double e_ref = 0, e_cons = 0, e_swap = 0, e_mat = 0, e_jac = 0, e_fd = 0, e_fdW = 0, e_tr = 0, e_sq = 0, e_upw = 0,
         e_roe = 0, e_rad = 0, e_avg = 0, minlam = 1e9;
  int nup = 0;
  for (int it = 0; it < 4000; it++) {
    Prim<double> L = rand_prim(r, inc), R = rand_prim(r, inc);
    Vec3<double> n = rand_normal(r);
    double A = r.log(1e-6, 1e2);
    Params<double> P = make_params(inc);
    if (it % 2) P.entropy_fix = 0;
    P.beta = r(1, 10);
    Prim<T> l = cast<T>(L), rr = cast<T>(R);
    Vec3<T> nt = cast<T>(n), mn = {-nt.x, -nt.y, -nt.z};
    Params<T> p = cast<T>(P);
    T a = T(A);
    // Reference values are taken at the rounded inputs' double originals; scale by area.
    Vec5<double> F = ref_flux(L, n, A, P);
    double sc = 20 * A;  // fluxes of these states reach about 20 per unit area
    worst(e_ref, diff(vec(physical_flux(l, nt, a, p)), F) / sc);
    worst(e_cons, diff(vec(roe_flux(l, l, nt, a, p)), vec(physical_flux(l, nt, a, p))) / sc);
    Vec5<double> f1 = vec(roe_flux(l, rr, nt, a, p)), f2 = vec(roe_flux(rr, l, mn, a, p));
    worst(e_swap, diff(f1, f2, -1) / sc);
    // Matrix form of the same flux.
    Mat5<double> M = dbl(roe_abs_matrix(l, rr, nt, a, p));
    Vec5<double> dq, FL = vec(physical_flux(l, nt, a, p)), FR = vec(physical_flux(rr, nt, a, p));
    Vec5<double> ql = prim5(L), qr = prim5(R);
    for (int i = 0; i < 5; i++) dq.a[i] = qr.a[i] - ql.a[i];
    Vec5<double> Md = mat5_vec(M, dq), f3;
    for (int i = 0; i < 5; i++) f3.a[i] = (FL.a[i] + FR.a[i] - Md.a[i]) / 2;
    worst(e_mat, diff(f1, f3) / sc);
    // Jacobians in this precision against the double version, and that against differences.
    Mat5<double> J = flux_jacobian(L, n, A, P), W = cons_from_prim(L, P);
    worst(e_jac, diff(dbl(flux_jacobian(l, nt, a, p)), J) / sc);
    // Traces of powers fix all eigenvalues (Newton's identities), repeated ones included.
    double lam[5];
    ref_speeds(L, R, n, P, lam);
    double lmax = 0;
    for (double x : lam) lmax = std::fmax(lmax, x), minlam = std::fmin(minlam, x);
    if (isd) {
      for (int j = 0; j < 5; j++) {
        double h = 1e-5;
        Vec5<double> up = ref_flux(bump(L, j, h), n, A, P), dn = ref_flux(bump(L, j, -h), n, A, P);
        for (int i = 0; i < 5; i++) worst(e_fd, std::fabs((up.a[i] - dn.a[i]) / (2 * h) - J.a[i][j]) / sc);
        if (!inc) {
          auto U = [&](Prim<double> q) {
            return Vec5<double>{{q.rho, q.rho * q.u, q.rho * q.v, q.rho * q.w,
                                 (P.p_inf + q.dp) / (P.gamma - 1) + q.rho * (q.u * q.u + q.v * q.v + q.w * q.w) / 2}};
          };
          Vec5<double> a1 = U(bump(L, j, h)), a2 = U(bump(L, j, -h));
          for (int i = 0; i < 5; i++) worst(e_fdW, std::fabs((a1.a[i] - a2.a[i]) / (2 * h) - W.a[i][j]));
        }
      }
      // The Roe state as a Prim, needed for cons_from_prim there.
      RoeAvg<double> av = roe_average(L, R, n, P);
      Prim<double> q{av.rho, av.u, av.v, av.w, inc ? 0 : av.rho * av.c * av.c / P.gamma - P.p_inf, 0, 0};
      Mat5<double> B = cons_form(roe_abs_matrix(L, R, n, 1.0, P), q, P), K = B;
      for (int k = 1; k <= 5; k++) {
        double tr = 0, ex = 0;
        for (int i = 0; i < 5; i++) tr += K.a[i][i], ex += std::pow(lam[i], k);
        worst(e_tr, std::fabs(tr - ex) / std::pow(lmax, k));
        K = mat5_mul(K, B);
      }
      Mat5<double> Ar = cons_form(flux_jacobian(q, n, 1.0, P), q, P);
      // Roe property: F(R) - F(L) = A dU, tested in conserved differences.
      Vec5<double> dU;
      if (inc) dU = {{R.dp - L.dp, R.u - L.u, R.v - L.v, R.w - L.w, 0}};
      else {
        auto U = [&](Prim<double> s) {
          return Vec5<double>{{s.rho, s.rho * s.u, s.rho * s.v, s.rho * s.w,
                               (P.p_inf + s.dp) / (P.gamma - 1) + s.rho * (s.u * s.u + s.v * s.v + s.w * s.w) / 2}};
        };
        Vec5<double> a1 = U(R), a2 = U(L);
        for (int i = 0; i < 5; i++) dU.a[i] = a1.a[i] - a2.a[i];
      }
      Vec5<double> dF = ref_flux(R, n, 1, P), F0 = ref_flux(L, n, 1, P);
      for (int i = 0; i < 5; i++) dF.a[i] -= F0.a[i];
      worst(e_roe, diff(mat5_vec(Ar, dU), dF) / 20);
      if (P.entropy_fix == 0) worst(e_sq, diff(mat5_mul(B, B), mat5_mul(Ar, Ar)) / (lmax * lmax));
      // At equal states M must be |A(q)|.
      Mat5<double> B0 = cons_form(roe_abs_matrix(L, L, n, 1.0, P), L, P), A0 = cons_form(flux_jacobian(L, n, 1.0, P), L, P);
      if (P.entropy_fix == 0) worst(e_avg, diff(mat5_mul(B0, B0), mat5_mul(A0, A0)) / (lmax * lmax));
    }
    // Supersonic: the flux must be the upwind one.
    if (!inc) {
      double cL = std::sqrt(1.4 * (P.p_inf + L.dp) / L.rho), cR = std::sqrt(1.4 * (P.p_inf + R.dp) / R.rho);
      Prim<double> L2 = L, R2 = R;
      double s = 4 + cL + cR;
      L2.u += s * n.x; L2.v += s * n.y; L2.w += s * n.z;
      R2.u += s * n.x; R2.v += s * n.y; R2.w += s * n.z;
      Params<T> p0 = p;
      p0.entropy_fix = 0;
      Vec5<double> fu = ref_flux(L2, n, 1, P);
      worst(e_upw, diff(vec(roe_flux(cast<T>(L2), cast<T>(R2), nt, T(1), p0)), fu) / maxabs(fu));
      nup++;
    }
    double l2[5];
    Params<double> P0 = P;
    P0.entropy_fix = 0;
    ref_speeds(L, L, n, P0, l2);
    worst(e_rad, std::fabs(double(spectral_radius(l, nt, a, p)) / (A * std::fmax(l2[3], l2[4])) - 1));
  }
  check(name("physical_flux against reference"), e_ref, eps);
  check(name("roe_flux(q,q) = physical_flux(q)"), e_cons, eps);
  check(name("roe_flux(L,R,n) = -roe_flux(R,L,-n)"), e_swap, eps);
  check(name("roe_flux = 0.5(FL+FR) - 0.5 M (R-L)"), e_mat, eps);
  check(name("spectral_radius = max |lambda|"), e_rad, eps);
  if (!isd) check(name("float flux_jacobian against double"), e_jac, eps);
  if (nup) check(name("supersonic roe_flux = upwind flux"), e_upw, eps * 10);
  if (isd) {
    check(name("flux_jacobian against central differences"), e_fd, 1e-9);
    if (!inc) check(name("cons_from_prim against central differences"), e_fdW, 1e-9);
    check(name("eigenvalues of |A|: 5 power traces = |lambda|"), e_tr, 1e-11);
    check(name("|A|^2 = A^2, Roe state"), e_sq, 1e-11);
    check(name("|A|^2 = A^2, equal states"), e_avg, 1e-11);
    check(name("Roe property F(R)-F(L) = A dU"), e_roe, 1e-12);
    printf("            smallest |lambda| in the sample %.1e (>= 0 by the traces above)\n", minlam);
  }
}

// Stationary contact (compressible) and shear layer (both sets): no flow through the face.
template <class T> void test_contact(bool inc) {
  const double eps = sizeof(T) == 8 ? 1e-14 : 1e-6;
  Rng r(5);
  double axis = 0, gen = 0;
  for (int it = 0; it < 2000; it++) {
    Params<T> P = cast<T>(make_params(inc));
    T dp = T(r(-0.4, 0.4));
    for (int dir = 0; dir < 4; dir++) {
      Vec3<double> n = {dir == 0 ? 1. : 0., dir == 1 ? 1. : 0., dir == 2 ? 1. : 0.};
      if (dir == 3) n = rand_normal(r);
      auto side = [&] {
        Prim<double> q = rand_prim(r, inc);
        double un = q.u * n.x + q.v * n.y + q.w * n.z;
        q.u -= un * n.x; q.v -= un * n.y; q.w -= un * n.z;
        if (dir == 0) q.u = 0;
        if (dir == 1) q.v = 0;
        if (dir == 2) q.w = 0;
        Prim<T> t = cast<T>(q);
        t.dp = dp;
        return t;
      };
      Prim<T> L = side(), R = side();
      Vec3<T> nt = cast<T>(n);
      Vec5<double> f = vec(roe_flux(L, R, nt, T(1), P));
      Vec5<double> ex = {{0, double(dp * nt.x), double(dp * nt.y), double(dp * nt.z), 0}};
      if (dir < 3) worst(axis, diff(f, ex)); else worst(gen, diff(f, ex));
    }
  }
  check(inc ? "incompressible: stationary shear layer, axis normal (exact)" : "compressible: stationary contact, axis normal (exact)", axis, 0);
  check(inc ? "incompressible: stationary shear layer, any normal" : "compressible: stationary contact, any normal", gen, eps * 5);
}

// Uniform flow through closed random hexahedra, and small disturbances, in float.
static void test_freestream() {
  Rng r(8);
  for (double mach : {0.15, 0.85}) {
    Params<double> P = make_params(false);
    Params<float> p = cast<float>(P);
    double al = 0.04, closed = 0, small = 0, small_dp = 0;
    Prim<double> q{1, mach * std::cos(al), 0, mach * std::sin(al), 0, 0, 0};
    double scale[5] = {mach, mach * mach, mach * mach, mach * mach, 2.5 * mach};
    for (int it = 0; it < 3000; it++) {
      double X[8][3];
      for (int c = 0; c < 8; c++)
        for (int d = 0; d < 3; d++) X[c][d] = ((c >> d) & 1) * (d == 2 ? 0.01 : 1.0) + r(-1, 1) * (d == 2 ? 0.002 : 0.2);
      static const int fc[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
      double sum[5] = {}, big = 0;
      for (auto& f : fc) {
        double a[3], b[3], s[3];
        for (int d = 0; d < 3; d++) a[d] = X[f[2]][d] - X[f[0]][d], b[d] = X[f[3]][d] - X[f[1]][d];
        s[0] = (a[1] * b[2] - a[2] * b[1]) / 2;
        s[1] = (a[2] * b[0] - a[0] * b[2]) / 2;
        s[2] = (a[0] * b[1] - a[1] * b[0]) / 2;
        double A = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        big = std::fmax(big, A);
        Vec3<double> n{s[0] / A, s[1] / A, s[2] / A};
        Vec5<double> F = vec(roe_flux(cast<float>(q), cast<float>(q), cast<float>(n), float(A), p));
        for (int i = 0; i < 5; i++) sum[i] += F.a[i];
      }
      for (int i = 0; i < 5; i++) worst(closed, std::fabs(sum[i]) / (big * scale[i]));
      // Disturbance of 1e-3 of the dynamic pressure and of the velocity.
      Prim<double> L = q, R = q;
      double e = 1e-3;
      for (Prim<double>* s : {&L, &R}) {
        s->rho += e * mach * mach * r(-1, 1);
        s->u += e * mach * r(-1, 1);
        s->v += e * mach * r(-1, 1);
        s->w += e * mach * r(-1, 1);
        s->dp += e * mach * mach * r(-1, 1);
      }
      Vec3<double> n = rand_normal(r);
      Vec5<double> Fd = vec(roe_flux(L, R, n, 1.0, P));
      Vec5<double> Ff = vec(roe_flux(cast<float>(L), cast<float>(R), cast<float>(n), 1.f, p));
      for (int i = 0; i < 5; i++) worst(small, std::fabs(Fd.a[i] - Ff.a[i]) / scale[i]);
      // Pressure force: the same error with n across the stream, where dp is all there is.
      Vec3<double> nc{-std::sin(al), 0, std::cos(al)};
      Fd = vec(roe_flux(L, R, nc, 1.0, P));
      Ff = vec(roe_flux(cast<float>(L), cast<float>(R), cast<float>(nc), 1.f, p));
      worst(small_dp, std::fabs(Fd.a[3] - Ff.a[3]) / scale[3]);
    }
    char nm[128];
    snprintf(nm, sizeof nm, "Mach %.2f: uniform flow, closed cell, relative residual", mach);
    check(nm, closed, 1e-6);
    snprintf(nm, sizeof nm, "Mach %.2f: 0.1%% disturbance, float - double, all rows", mach);
    check(nm, small, 2e-6);
    snprintf(nm, sizeof nm, "Mach %.2f: 0.1%% disturbance, float - double, normal force", mach);
    check(nm, small_dp, 1e-6);
  }
}

template <class T> void test_muscl() {
  const double eps = sizeof(T) == 8 ? 1e-14 : 1e-6;
  Params<T> P = cast<T>(make_params(false));
  Rng r(3);
  double quad = 0, bound = 0, flat = 0, mirror = 0, extremum = 0, smooth = 0;
  for (int it = 0; it < 20000; it++) {
    double a = r(-1, 1), b = r(-1, 1), c = r(-1, 1);
    // Cell averages of a + b x + c x^2 on unit cells centred at -1, 0, 1.
    auto avg = [&](double x) { return a + b * x + c * (x * x + 1. / 12); };
    P.limiter = 0;
    double l = muscl(T(avg(-1)), T(avg(0)), T(avg(1)), 1, P), rr = muscl(T(avg(-1)), T(avg(0)), T(avg(1)), -1, P);
    worst(quad, std::fabs(l - (a + b / 2 + c / 4)));
    worst(quad, std::fabs(rr - (a - b / 2 + c / 4)));
    P.limiter = 1;
    double s = r.log(1e-9, 1);
    T qm = T(a), q0 = T(a + s * b), qp = T(a + s * (b + c));
    double f = muscl(qm, q0, qp, 1, P), lo = std::fmin(q0, qp), hi = std::fmax(q0, qp);
    worst(bound, std::fmax(f - hi, lo - f));
    worst(mirror, std::fabs(f - double(muscl(qp, q0, qm, -1, P))));
    worst(flat, std::fabs(double(muscl(T(a), T(a), T(a), 1, P)) - double(T(a))));
    if (double(q0 - qm) * double(qp - q0) < -1e-9) worst(extremum, std::fabs(f - double(q0)));
    // Limited value on smooth data (step h = 1e-2) stays close to the unlimited one.
    double h = 1e-2, x = r(0.2, 1.2);
    double v[3] = {std::sin(x - h), std::sin(x), std::sin(x + h)};
    double w = muscl(T(v[0]), T(v[1]), T(v[2]), 1, P);
    P.limiter = 0;
    worst(smooth, std::fabs(w - double(muscl(T(v[0]), T(v[1]), T(v[2]), 1, P))));
  }
  check("muscl: exact for parabolas without limiter", quad, eps);
  check("muscl: limited value outside its two cells by", bound, 1.1e-5);
  check("muscl: mirror symmetry (exact)", mirror, 0);
  check("muscl: zero differences (exact)", flat, 0);
  check("muscl: first order at extrema (exact)", extremum, 0);
  check("muscl: limited - unlimited on smooth data, h = 0.01", smooth, 1e-4);
}

template <class T> void test_viscous(bool inc) {
  const bool isd = sizeof(T) == 8;
  const double eps = isd ? 1e-13 : 3e-6;
  char nm[128];
  auto name = [&](const char* s) { snprintf(nm, sizeof nm, "%s: %s", inc ? "incompressible" : "compressible", s); return nm; };
  Rng r(21);
  double e_ref = 0, e_rot = 0, e_thin = 0, e_t = 0;
  for (int it = 0; it < 4000; it++) {
    CaseIn<double> c = rand_case(r, inc);
    CaseIn<T> t = cast<T>(c);
    double G[3][3] = {{c.g.u.x, c.g.u.y, c.g.u.z}, {c.g.v.x, c.g.v.y, c.g.v.z}, {c.g.w.x, c.g.w.y, c.g.w.z}};
    double N[3] = {c.n.x, c.n.y, c.n.z}, V[3] = {c.L.u, c.L.v, c.L.w}, H[3] = {c.g.t.x, c.g.t.y, c.g.t.z};
    double div = G[0][0] + G[1][1] + G[2][2], gm = 0;
    for (auto& a : G) for (double x : a) gm = std::fmax(gm, std::fabs(x));
    for (double x : H) gm = std::fmax(gm, std::fabs(x));
    Vec5<double> ref{};
    double cp = 1 / 0.4;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        double tau = (c.mu + c.mut) * (G[i][j] + G[j][i] - (i == j && !inc ? 2. / 3 * div : 0));
        ref.a[i + 1] += tau * N[j] * c.area;
        if (!inc) ref.a[4] += V[i] * tau * N[j] * c.area;
      }
      if (!inc) ref.a[4] += cp * (c.mu / 0.72 + c.mut / 0.9) * H[i] * N[i] * c.area;
    }
    double sc = 10 * (c.mu + c.mut) * gm * c.area;
    worst(e_ref, diff(vec(viscous_flux(t.L, t.g, t.n, t.area, t.mu, t.mut, t.P)), ref) / sc);
    // Rigid rotation carries no stress.
    Grad<T> g = t.g;
    g.u.x = g.v.y = g.w.z = 0;
    g.v.x = -g.u.y; g.w.x = -g.u.z; g.w.y = -g.v.z;
    g.t = {0, 0, 0};
    worst(e_rot, maxabs(vec(viscous_flux(t.L, g, t.n, t.area, t.mu, t.mut, t.P))) / sc);
    // Gradients along n only: the flux must equal J (qR - qL) for small steps.
    if (isd) {
      Prim<double> L = c.L, R = c.L;
      double h = 1e-8;
      R.rho += inc ? 0 : h * r(-1, 1);
      R.u += h * r(-1, 1); R.v += h * r(-1, 1); R.w += h * r(-1, 1); R.dp += h * r(-1, 1);
      auto along = [&](double dq) { return Vec3<double>{dq * c.n.x / c.d, dq * c.n.y / c.d, dq * c.n.z / c.d}; };
      Grad<double> gn = c.g;
      gn.u = along(R.u - L.u); gn.v = along(R.v - L.v); gn.w = along(R.w - L.w);
      gn.t = along(temperature(R, c.P) - temperature(L, c.P));
      Vec5<double> dq, a = prim5(R), b = prim5(L);
      for (int i = 0; i < 5; i++) dq.a[i] = a.a[i] - b.a[i];
      Vec5<double> f = vec(viscous_flux(L, gn, c.n, c.area, c.mu, c.mut, c.P));
      Vec5<double> j = mat5_vec(viscous_jacobian_thin(L, c.d, c.n, c.area, c.mu, c.mut, c.P), dq);
      worst(e_thin, diff(f, j) / ((c.mu + c.mut) * c.area * h / c.d));
    }
    double T0 = inc ? 1 : 1.4 * (1 / 1.4 + c.L.dp) / c.L.rho, S = 198.6 / 460;
    double m0 = inc ? c.P.mu_inf : c.P.mu_inf * std::pow(T0, 1.5) * (1 + S) / (T0 + S);
    worst(e_t, std::fabs(double(viscosity(temperature(t.L, t.P), t.P)) / m0 - 1));
  }
  check(name("temperature, Sutherland viscosity"), e_t, eps);
  check(name("viscous_flux against tensor reference"), e_ref, eps);
  check(name("viscous_flux of rigid rotation"), e_rot, eps);
  if (isd) check(name("viscous_jacobian_thin (step 1e-8)"), e_thin, 1e-5);
}

// SST written directly from the formulas in PLAN.md section 4.2, 1e-20 included.
struct RefSst { double F1, F2, mut, sigk, sigw, beta, gamma, cross, sk, som; };
static RefSst ref_sst(CaseIn<double> c) {
  double rho = c.P.incompressible ? 1 : c.L.rho, k = c.L.k, w = c.L.om, d = c.d, nu = c.mu / rho;
  double G[3][3] = {{c.g.u.x, c.g.u.y, c.g.u.z}, {c.g.v.x, c.g.v.y, c.g.v.z}, {c.g.w.x, c.g.w.y, c.g.w.z}};
  double S2 = 0, O2 = 0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      S2 += 2 * std::pow((G[i][j] + G[j][i]) / 2, 2);
      O2 += 2 * std::pow((G[i][j] - G[j][i]) / 2, 2);
    }
  double kw = c.g.k.x * c.g.om.x + c.g.k.y * c.g.om.y + c.g.k.z * c.g.om.z;
  double CD = std::max(2 * rho * 0.856 / w * kw, 1e-20);
  double t1 = std::sqrt(k) / (0.09 * w * d), t2 = 500 * nu / (d * d * w);
  double a1 = std::min(std::max(t1, t2), 4 * rho * 0.856 * k / (CD * d * d)), a2 = std::max(2 * t1, t2);
  RefSst r;
  r.F1 = std::tanh(std::pow(a1, 4));
  r.F2 = std::tanh(a2 * a2);
  auto mix = [&](double x, double y) { return r.F1 * x + (1 - r.F1) * y; };
  r.sigk = mix(0.85, 1);
  r.sigw = mix(0.5, 0.856);
  r.beta = mix(0.075, 0.0828);
  r.gamma = mix(0.075 / 0.09 - 0.5 * 0.41 * 0.41 / std::sqrt(0.09), 0.0828 / 0.09 - 0.856 * 0.41 * 0.41 / std::sqrt(0.09));
  r.mut = rho * 0.31 * k / std::max(0.31 * w, std::sqrt(O2) * r.F2);
  double x4 = std::pow(a1, 4);  // 1 - tanh(x) = exp(-x)/cosh(x), free of cancellation
  r.cross = 2 * (x4 > 300 ? 0 : std::exp(-x4) / std::cosh(x4)) * rho * 0.856 / w * kw;
  double Pr = r.mut * (c.P.sst_vorticity ? O2 : S2);
  r.sk = std::min(Pr, 20 * 0.09 * rho * w * k) - 0.09 * rho * w * k;
  r.som = r.gamma / (r.mut / rho) * Pr - r.beta * rho * w * w + r.cross;
  return r;
}
template <class T> void test_sst() {
  const bool isd = sizeof(T) == 8;
  const double eps = isd ? 1e-12 : 2e-5;
  Rng r(31);
  double e_pt = 0, e_f = 0, e_src = 0, e_diag = 0, e_floor = 0, e_wall = 0, neg = 0, e_adv = 0;
  int n1 = 0, nmid = 0, n0 = 0, lim = 0;
  for (int it = 0; it < 40000; it++) {
    CaseIn<double> c = rand_case(r, it & 1);
    // Half of the samples follow boundary-layer scaling so that F1 and F2 take middle values.
    if (it & 2) {
      double s = r.log(0.05, 20);
      c.L.om = std::sqrt(c.L.k) / (0.09 * c.d) / s;
      c.g.om = {r(-1, 1) * c.L.om / c.d, r(-1, 1) * c.L.om / c.d, r(-1, 1) * c.L.om / c.d};
      double sh = c.L.om * r.log(0.03, 30);
      c.g.u = {r(-.1, .1) * sh, r(-.1, .1) * sh, sh};
      c.g.v = {0, 0, r(-.1, .1) * sh};
      c.g.w = {r(-.1, .1) * sh, 0, r(-.1, .1) * sh};
    }
    CaseIn<T> t = cast<T>(c);
    RefSst f = ref_sst(c);
    SstPoint<T> s = sst_point(t.L, t.g, t.mu, t.d, t.P);
    SstSource<T> q = sst_source(s, t.L, t.g, t.P);
    if (f.F1 > 0.999) n1++; else if (f.F1 < 0.001) n0++; else nmid++;
    worst(e_f, std::fabs(double(s.F1) - f.F1));
    worst(e_f, std::fabs(double(s.F2) - f.F2));
    for (auto p : {std::pair<double, double>{s.mut, f.mut}, {s.sigk, f.sigk}, {s.sigw, f.sigw}, {s.beta, f.beta}, {s.gamma, f.gamma}})
      worst(e_pt, std::fabs(p.first / p.second - 1));
    double rho = c.P.incompressible ? 1 : c.L.rho, w = c.L.om, k = c.L.k;
    double kw = std::fabs(c.g.k.x * c.g.om.x) + std::fabs(c.g.k.y * c.g.om.y) + std::fabs(c.g.k.z * c.g.om.z);
    double dk = 0.09 * rho * w * k, crs = 2 * rho * 0.856 / w * kw;
    double prod_w = f.som + f.beta * rho * w * w - f.cross;
    if (f.sk > 18.9 * dk) lim++;
    worst(e_pt, std::fabs(double(s.cross) - f.cross) / crs);
    worst(e_src, std::fabs(double(q.sk) - f.sk) / (std::fabs(f.sk) + 2 * dk));
    worst(e_src, std::fabs(double(q.som) - f.som) / (prod_w + f.beta * rho * w * w + crs));
    worst(e_diag, std::fabs(double(q.dk) / (0.09 * rho * w) - 1));
    worst(e_diag, std::fabs(double(q.dom) / (2 * f.beta * rho * w + std::fmax(-f.cross, 0) / w) - 1) );
    worst(neg, std::fmax(-double(q.dk), -double(q.dom)));
    for (double fl : {1e-2, 1e-4, 1e-10}) {
      SstPoint<T> z = sst_point_floor(t.L, t.g, t.mu, t.d, t.P, T(fl));
      worst(e_floor, std::fabs(double(z.F1) - double(s.F1)));
      worst(e_floor, std::fabs(double(z.mut) - double(s.mut)) / double(s.mut));
    }
    worst(e_wall, std::fabs(double(omega_wall(t.mu, T(rho), t.d)) / (60 * c.mu / (rho * 0.075 * c.d * c.d)) - 1));
    // Upwinding, and mass flux with beta removed.
    T md = mass_flux(physical_flux(t.L, t.n, t.area, t.P), t.P);
    double m = rho * (c.L.u * c.n.x + c.L.v * c.n.y + c.L.w * c.n.z) * c.area;
    Turb2<T> af = sst_advective_flux(md, t.L.k, t.L.om, t.R.k, t.R.om);
    worst(e_adv, std::fabs(double(af.k) - m * (m > 0 ? c.L.k : c.R.k)) / (4 * c.area * (c.L.k + c.R.k)));
    worst(e_adv, std::fabs(double(af.om) - m * (m > 0 ? c.L.om : c.R.om)) / (4 * c.area * (c.L.om + c.R.om)));
    Turb2<T> df = sst_diffusive_flux(t.g, t.n, t.area, t.mu, s.mut, s.sigk, s.sigw);
    double gs = std::fabs(c.g.k.x) + std::fabs(c.g.k.y) + std::fabs(c.g.k.z), go = std::fabs(c.g.om.x) + std::fabs(c.g.om.y) + std::fabs(c.g.om.z);
    double dk1 = (c.mu + f.sigk * f.mut) * c.area, dw1 = (c.mu + f.sigw * f.mut) * c.area;
    worst(e_adv, std::fabs(double(df.k) - dk1 * (c.g.k.x * c.n.x + c.g.k.y * c.n.y + c.g.k.z * c.n.z)) / (dk1 * gs));
    worst(e_adv, std::fabs(double(df.om) - dw1 * (c.g.om.x * c.n.x + c.g.om.y * c.n.y + c.g.om.z * c.n.z)) / (dw1 * go));
  }
  printf("            samples with F1 ~ 1: %d, in between: %d, ~ 0: %d; production limiter active: %d\n", n1, nmid, n0, lim);
  check("sst_point: F1, F2 against reference (with 1e-20)", e_f, eps);
  check("sst_point: mut, sig, beta, gamma, cross (relative)", e_pt, eps);
  check("sst_source: sk, som (relative to their terms)", e_src, eps);
  check("sst_source: dk, dom (relative)", e_diag, eps);
  check("sst_source: most negative dk, dom", neg, 0);
  check("sst: CDkw floor 1e-2, 1e-4, 1e-10 against 1e-6", e_floor, 0);
  check("sst: omega_wall", e_wall, eps);
  check("sst: advective and diffusive flux", e_adv, eps);
  // Extremes: k = 0, no gradients, tiny and huge distances.
  int bad = 0;
  for (double k : {0., 1e-30, 1e-9, 1e-1})
    for (double w : {1e-3, 40., 1e10})
      for (double d : {1e-8, 1e-3, 100.}) {
        CaseIn<double> c = rand_case(r, false);
        c.L.k = k; c.L.om = w;
        c.g = {};
        CaseIn<T> t = cast<T>(c);
        SstPoint<T> s = sst_point(t.L, t.g, t.mu, T(d), t.P);
        SstSource<T> q = sst_source(s, t.L, t.g, t.P);
        for (T x : {s.F1, s.F2, s.mut, s.sigk, s.sigw, s.beta, s.gamma, s.cross, q.sk, q.som, q.dk, q.dom})
          if (!std::isfinite(x)) bad++;
      }
  check("sst: non-finite results for k = 0 and extreme d, omega", bad, 0);
}

template <class T> void test_blocks() {
  const bool isd = sizeof(T) == 8;
  const double eps = isd ? 1e-13 : 1e-5;
  Rng r(41);
  double e_lu = 0, e_inv = 0, e_impl[2] = {0, 0}, e_line = 0, e_rho = 0;
  int flags = 0;
  for (int it = 0; it < 4000; it++) {
    Mat5<T> A;
    Vec5<T> b;
    for (int i = 0; i < 5; i++) {
      b.a[i] = T(r(-1, 1));
      for (int j = 0; j < 5; j++) A.a[i][j] = T(r(-1, 1));
    }
    if (it % 2) A.a[0][0] = 0;  // pivoting is needed
    Lu5<T> f = lu5_factor(A);
    flags += f.singular;
    // Backward error: |Ax - b| / (|A||x| + |b|), independent of the conditioning.
    auto berr = [](Mat5<double> M, Vec5<double> x, Vec5<double> rhs) {
      return diff(mat5_vec(M, x), rhs) / (5 * maxabs(M) * maxabs(x) + maxabs(rhs));
    };
    auto vd = [](Vec5<T> v) { Vec5<double> o; for (int i = 0; i < 5; i++) o.a[i] = v.a[i]; return o; };
    worst(e_lu, berr(dbl(A), vd(lu5_solve(f, b)), vd(b)));
    Mat5<double> I = mat5_mul(dbl(A), dbl(mat5_inverse(A)));
    worst(e_inv, diff(I, mat5_identity<double>()) / (maxabs(dbl(A)) * maxabs(dbl(mat5_inverse(A))) * 5));
    // Implicit block of a real cell.
    for (int inc = 0; inc < 2; inc++) {
      CaseIn<double> cd = rand_case(r, inc);
      CaseIn<T> c = cast<T>(cd);
      Mat5<T> D = mat5_axpy(roe_abs_matrix(c.L, c.R, c.n, c.area, c.P), spectral_radius(c.L, c.n, c.area, c.P) * T(0.01), cons_from_prim(c.L, c.P));
      Vec5<T> rhs;
      for (int i = 0; i < 5; i++) rhs.a[i] = c.area * b.a[i];
      if (inc) rhs.a[4] = 0;
      Lu5<T> g = lu5_factor(D);
      flags += g.singular;
      Vec5<T> x = lu5_solve(g, rhs);
      worst(e_impl[inc], berr(dbl(D), vd(x), vd(rhs)));
      if (inc) worst(e_rho, std::fabs(double(x.a[0])));
    }
  }
  // Implicit lines of 60 cells, with the real matrices, residual checked in double.
  for (int it = 0; it < 60; it++) {
    const int N = 60;
    bool inc = it & 1;
    static Mat5<T> lo[N], di[N], up[N];
    Vec5<T> rhs[N], x[N + 1];
    BtRow<T> row = bt_start<T>(), rows[N];
    Vec3<double> n = rand_normal(r);
    Prim<double> q[N + 2];
    Params<double> Pd = make_params(inc);
    Params<T> P = cast<T>(Pd);
    Prim<double> base = rand_prim(r, inc);
    for (int j = 0; j < N + 2; j++) {
      q[j] = base;
      q[j].u += r(-.1, .1); q[j].v += r(-.1, .1); q[j].w += r(-.1, .1); q[j].dp += r(-.1, .1);
    }
    for (int j = 0; j < N; j++) {
      Prim<T> m = cast<T>(q[j]), c = cast<T>(q[j + 1]), pl = cast<T>(q[j + 2]);
      Vec3<T> nt = cast<T>(n);
      T h = T(0.5);
      Mat5<T> Ml = roe_abs_matrix(m, c, nt, T(1), P), Mr = roe_abs_matrix(c, pl, nt, T(1), P);
      lo[j] = mat5_axpy(mat5_scale(flux_jacobian(m, nt, T(1), P), -h), -h, Ml);
      up[j] = mat5_axpy(mat5_scale(flux_jacobian(pl, nt, T(1), P), h), -h, Mr);
      di[j] = mat5_axpy(mat5_axpy(mat5_scale(cons_from_prim(c, P), T(0.05)), h, Ml), h, Mr);
      for (int i = 0; i < 5; i++) rhs[j].a[i] = inc && i == 4 ? T(0) : T(r(-1, 1));
      row = rows[j] = bt_forward(lo[j], di[j], up[j], rhs[j], row);
    }
    flags += row.singular;
    x[N] = {};
    for (int j = N - 1; j >= 0; j--) x[j] = bt_backward(rows[j], x[j + 1]);
    double xm = 0, am = 0, res = 0;
    auto vd = [](Vec5<T> v) { Vec5<double> o; for (int i = 0; i < 5; i++) o.a[i] = v.a[i]; return o; };
    for (int j = 0; j < N; j++) xm = std::fmax(xm, maxabs(vd(x[j]))), am = std::fmax(am, maxabs(dbl(di[j])));
    for (int j = 0; j < N; j++) {
      Vec5<double> s = mat5_vec(dbl(di[j]), vd(x[j]));
      Vec5<double> a = j ? mat5_vec(dbl(lo[j]), vd(x[j - 1])) : Vec5<double>{}, b = mat5_vec(dbl(up[j]), vd(x[j + 1]));
      for (int i = 0; i < 5; i++) worst(res, std::fabs(s.a[i] + a.a[i] + b.a[i] - double(rhs[j].a[i])));
    }
    worst(e_line, res / (am * xm + 1));
  }
  check("blocks: random 5x5 solve, backward error", e_lu, eps);
  check("blocks: A * inverse(A) - I, scaled by |A||inv A|", e_inv, eps);
  check("blocks: compressible implicit block, backward error", e_impl[0], eps);
  check("blocks: incompressible implicit block, backward error", e_impl[1], eps);
  check("blocks: incompressible d(rho) (exact)", e_rho, 0);
  check("blocks: lines of 60 cells, both sets, backward error", e_line, eps);
  check("blocks: false singular flags", flags, 0);
  Mat5<T> S = mat5_identity<T>();
  S.a[2][2] = 0;
  check("blocks: singular matrix is flagged (1 = missed)", lu5_factor(S).singular ? 0 : 1, 0);
}

// HLLC and AUSM+-up: equal states, exchanged sides, supersonic flow, contacts and shear layers at rest, a shock at rest (HLLC).
template <class T> void test_schemes() {
  const double eps = sizeof(T) == 8 ? 1e-13 : 5e-6;
  for (int scheme : {CFD_FLUX_HLLC, CFD_FLUX_AUSM}) {
    Rng r(21);
    double same = 0, swap = 0, upw = 0, rest = 0, shock = 0;
    for (int it = 0; it < 4000; it++) {
      Params<double> D = make_params(false); D.flux = scheme;
      Params<T> P = cast<T>(D);
      Prim<double> L = rand_prim(r, false), R = rand_prim(r, false);
      Vec3<double> n = rand_normal(r);
      Vec3<T> nt = cast<T>(n), mn = {-nt.x, -nt.y, -nt.z};
      Prim<T> l = cast<T>(L), rr = cast<T>(R);
      worst(same, diff(vec(upwind_flux(l, l, nt, T(1), P)), ref_flux(L, n, 1, D)) / 20);
      worst(swap, diff(vec(upwind_flux(l, rr, nt, T(1), P)), vec(upwind_flux(rr, l, mn, T(1), P)), -1) / 20);
      Prim<double> A = L, B = R;
      for (auto* q : {&A, &B}) { q->u += 9 * n.x; q->v += 9 * n.y; q->w += 9 * n.z; }
      Vec5<double> up = ref_flux(A, n, 1, D);
      worst(upw, diff(vec(upwind_flux(cast<T>(A), cast<T>(B), nt, T(1), P)), up) / maxabs(up));
      // Flow along the face only, equal pressure.
      for (auto* q : {&L, &R}) { double un = q->u * n.x + q->v * n.y + q->w * n.z; q->u -= un * n.x; q->v -= un * n.y; q->w -= un * n.z; q->dp = 0.2; }
      Vec5<double> ex = {{0, 0.2 * n.x, 0.2 * n.y, 0.2 * n.z, 0}};
      worst(rest, diff(vec(upwind_flux(cast<T>(L), cast<T>(R), nt, T(1), P)), ex));
      // Steady normal shock: both sides have the same flux, and HLLC returns it.
      double M = r(1.05, 4), c = 1, x = 1 + 2.8 / 2.4 * (M * M - 1), d = 2.4 * M * M / (0.4 * M * M + 2);
      Prim<double> a{1, M * c * n.x, M * c * n.y, M * c * n.z, 0, 0, 0}, b{d, a.u / d, a.v / d, a.w / d, (x - 1) / 1.4, 0, 0};
      if (scheme == CFD_FLUX_HLLC) { Vec5<double> f = ref_flux(a, n, 1, D); worst(shock, diff(vec(upwind_flux(cast<T>(a), cast<T>(b), nt, T(1), P)), f) / maxabs(f)); }
    }
    const char* w = scheme == CFD_FLUX_HLLC ? "HLLC" : "AUSM+-up";
    char nm[100];
    auto name = [&](const char* s) { snprintf(nm, sizeof nm, "%s: %s", w, s); return nm; };
    check(name("equal states give the physical flux"), same, eps);
    check(name("flux(L,R,n) = -flux(R,L,-n)"), swap, eps);
    check(name("supersonic flux = upwind flux"), upw, eps * 10);
    check(name("contact and shear layer at rest"), rest, eps);
    if (scheme == CFD_FLUX_HLLC) check(name("steady normal shock kept"), shock, eps * 10);
  }
}

// Spalart-Allmaras. In the logarithmic layer nu-tilde = kappa u_tau d solves the equation exactly for large chi.
template <class T> void test_sa() {
  const double eps = sizeof(T) == 8 ? 1e-11 : 2e-5;
  Rng r(31);
  double lg = 0, wall = 0, dd = 0, fin = 0;
  for (int it = 0; it < 4000; it++) {
    Params<double> D = make_params(false); D.sa = 1;
    Params<T> P = cast<T>(D);
    double d = r.log(1e-5, 1), ut = r.log(1e-3, 0.1), rho = r(0.5, 1.5), nut = 0.41 * ut * d, mu = rho * nut / 1e9;
    Vec3<double> n = rand_normal(r), t{n.y, -n.x, 0};
    double tl = std::sqrt(t.x * t.x + t.y * t.y); t.x /= tl; t.y /= tl;
    double S = ut / (0.41 * d);
    Grad<double> g{};
    g.u = {S * t.x * n.x, S * t.x * n.y, S * t.x * n.z}; g.v = {S * t.y * n.x, S * t.y * n.y, S * t.y * n.z};
    g.k = {0.41 * ut * n.x, 0.41 * ut * n.y, 0.41 * ut * n.z};
    Prim<double> q{rho, 0, 0, 0, 0, nut, 1};
    SstSource<T> s = sa_source(cast<T>(q), cast<T>(g), T(mu), T(d), P);
    double diffusion = rho * 1.5 * 0.1681 * ut * ut;
    worst(lg, std::fabs(double(s.sk) + diffusion) / diffusion);
    // mut = rho nut there; zero at the wall
    worst(wall, std::fabs(double(sa_point(cast<T>(q), T(mu), P).mut) / (rho * nut) - 1));
    q.k = 0; worst(wall, std::fabs(double(sa_point(cast<T>(q), T(mu), P).mut)));
    // Arbitrary states stay finite, and the implicit part never helps growth.
    CaseIn<double> c = rand_case(r, false); c.P.sa = 1;
    double cap = r.log(1e-4, 1e5) * c.mu / c.L.rho; c.L.k = cap; c.g.k = {cap / c.d, 0, 0};
    SstSource<T> y = sa_source(cast<T>(c.L), cast<T>(c.g), T(c.mu), T(c.d), cast<T>(c.P));
    SstSource<double> z = sa_source(c.L, c.g, c.mu, c.d, c.P);
    if (!std::isfinite(double(y.sk) + double(y.dk)) || y.dk < T(0)) fin = 1;
    double nd = cap / c.d, big = c.L.rho * (4 * nd * nd + z.dk / c.L.rho * cap + 0.14 * cap * std::sqrt(vorticity2(c.g)));
    worst(dd, std::fabs(double(y.sk) - z.sk) / big);
  }
  // chi = 1e9 is not infinite: the exact balance is missed by a few times 1 / chi.
  check("SA: production, destruction and diffusion balance in the log layer", lg, std::max(eps, 2e-8));
  check("SA: eddy viscosity far from and at the wall", wall, eps);
  check("SA: source against double, relative to its parts", dd, eps * 5);
  check("SA: any state gives finite values", fin, 0);
}

template <class T> void all() {
  prec = sizeof(T) == 8 ? "double" : "float";
  for (int inc = 0; inc < 2; inc++) {
    test_convective<T>(inc);
    test_contact<T>(inc);
    test_viscous<T>(inc);
  }
  test_muscl<T>();
  test_sst<T>();
  test_schemes<T>();
  test_sa<T>();
  test_blocks<T>();
}
int main() {
  all<double>();
  all<float>();
  test_freestream();
  printf("test_physics: %d failure(s)\n", failures);
  return failures != 0;
}
