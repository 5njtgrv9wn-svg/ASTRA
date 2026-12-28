// O-mesh lines on one shell around the body.
//
// A shell (offset of the reference body by d) is mapped conformally: (m, theta) with m = integral ds/rho flattens it to a
// strip whose two edges are the symmetry line, and zeta = tanh((m + i theta)/2) turns the strip into the unit disc, with nose
// and tail as ordinary points of the circle. The wing section is a hole in the disc.
// Mesh lines are field lines: the wing is a conductor, and the circle takes up a given flux. If every circle segment takes up
// exactly the flux that leaves its wing segment, the line from wing node i ends at circle node i. One linear system gives the
// flux. The lines leave the wing at right angles and cannot cross while all fluxes are positive.
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace mesh {
using Cx = std::complex<double>;
inline Cx inv(Cx z) { double m = 1 / std::norm(z); return {z.real() * m, -z.imag() * m}; }   // much faster than 1.0 / z

// Solves A x = r in place by Gauss elimination with row pivoting.
inline void solve(std::vector<double>& A, std::vector<double>& r) {
    const int N = int(r.size());
    for (int c = 0; c < N; ++c) {                      // Gauss with row pivoting
      int pv = c; for (int i = c + 1; i < N; ++i) if (std::abs(A[size_t(i) * N + c]) > std::abs(A[size_t(pv) * N + c])) pv = i;
      if (pv != c) { for (int k = c; k < N; ++k) std::swap(A[size_t(c) * N + k], A[size_t(pv) * N + k]); std::swap(r[c], r[pv]); }
      double d = 1 / A[size_t(c) * N + c];
      for (int i = c + 1; i < N; ++i) {
        double f = A[size_t(i) * N + c] * d; if (f == 0) continue;
        double *x = &A[size_t(i) * N], *y = &A[size_t(c) * N];
        for (int k = c; k < N; ++k) x[k] -= f * y[k];
        r[i] -= f * r[c];
      }
    }
    for (int c = N; c-- > 0;) { for (int k = c + 1; k < N; ++k) r[c] -= A[size_t(c) * N + k] * r[k]; r[c] /= A[size_t(c) * N + c]; }
}

struct FieldLines {
  int n;                         // nodes around, closed
  std::vector<Cx> w, o;          // wing nodes and circle nodes
  std::vector<double> q;         // flux of each segment i -> i+1, sum 1
  std::vector<Cx> oa, ob; std::vector<int> os;   // circle segments cut into short chords
  static constexpr int cut = 3;

  // Mean of log|z - t| over the straight panel a-b.
  static double panel_log(Cx z, Cx a, Cx b) {
    Cx t = b - a; double L = std::abs(t); Cx u = (z - a) / t;      // panel is 0..1 on the real axis
    double x = u.real(), y = u.imag();
    auto g = [&](double s) { double r2 = s * s + y * y; return r2 > 0 ? 0.5 * s * std::log(r2) : 0.0; };
    double ang = y == 0 ? 0 : y * (std::atan((1 - x) / y) + std::atan(x / y));
    return std::log(L) + g(1 - x) + g(x) + ang - 1;
  }
  // Mean of 1/(z - t) over the panel.
  static Cx panel_inv(Cx z, Cx a, Cx b, Cx mid, double L2) {
    Cx r = z - mid;
    if (std::norm(r) > 36 * L2) return inv(r);
    return std::log((z - a) / (z - b)) / (b - a);
  }
  // Mean of 1/(z - t) over the arc of the unit circle from a to b (angle da), z inside.
  static Cx arc_inv(Cx z, Cx a, Cx b, Cx mid, double da) {
    if (std::norm(z - mid) > 36 * da * da || std::norm(z) < 1e-8) return inv(z - mid);
    return std::log(b * (z - a) / (a * (z - b))) / (Cx(0, 1) * z * da);
  }
  std::vector<Cx> wm; std::vector<double> wl, ol; std::vector<Cx> am;   // arc middles; ol holds arc angles

  FieldLines(std::vector<Cx> wing, std::vector<Cx> circle) : n(int(wing.size())), w(std::move(wing)), o(std::move(circle)) {
    for (int i = 0; i < n; ++i) {
      Cx a = o[i], b = o[(i + 1) % n], r = std::pow(b / a, 1.0 / cut);
      for (int c = 0; c < cut; ++c) { oa.push_back(a * std::pow(r, c)); ob.push_back(c == cut - 1 ? b : a * std::pow(r, c + 1)); os.push_back(i); }
      wm.push_back(0.5 * (w[i] + w[(i + 1) % n])); wl.push_back(std::norm(w[(i + 1) % n] - w[i]));
    }
    for (int i = 0; i < n; ++i) { Cx t = o[(i + 1) % n] / o[i]; am.push_back(o[i] * std::sqrt(t)); ol.push_back(std::arg(t)); }
    // Potential at the middle of every wing panel equals one unknown constant; total flux 1.
    int N = n + 1; std::vector<double> A(size_t(N) * N), r(N);
    for (int p = 0; p < n; ++p) {
      Cx z = wm[p];
      for (int i = 0; i < n; ++i) A[size_t(p) * N + i] = panel_log(z, w[i], w[(i + 1) % n]) + std::log(std::abs(1.0 - std::conj(wm[i]) * z));
      for (size_t c = 0; c < oa.size(); ++c) A[size_t(p) * N + os[c]] -= 2.0 / cut * panel_log(z, oa[c], ob[c]);
      A[size_t(p) * N + n] = -1;
    }
    for (int i = 0; i < n; ++i) A[size_t(n) * N + i] = 1;
    r[n] = 1;
    solve(A, r);
    r.pop_back(); q = r;
  }
  // Flux of each wing segment when the circle is simply grounded, so that lines meet it squarely (sum 1), with panel middles.
  static std::vector<double> grounded(const std::vector<Cx>& w, std::vector<Cx>& mid) {
    int n = int(w.size()), N = n + 1; std::vector<double> A(size_t(N) * N), r(N); mid.resize(n);
    for (int i = 0; i < n; ++i) mid[i] = 0.5 * (w[i] + w[(i + 1) % n]);
    for (int p = 0; p < n; ++p) {
      for (int i = 0; i < n; ++i) A[size_t(p) * N + i] = panel_log(mid[p], w[i], w[(i + 1) % n]) - std::log(std::abs(1.0 - std::conj(mid[i]) * mid[p]));
      A[size_t(p) * N + n] = -1; A[size_t(n) * N + p] = 1;
    }
    r[n] = 1; solve(A, r); r.pop_back(); return r;
  }
  double min_flux() const { return *std::min_element(q.begin(), q.end()); }

  Cx slope(Cx z) const {                               // dF/dz
    Cx s = 0;
    for (int i = 0; i < n; ++i) s += q[i] * (panel_inv(z, w[i], w[(i + 1) % n], wm[i], wl[i]) - std::conj(wm[i]) * inv(1.0 - std::conj(wm[i]) * z));
    for (int i = 0; i < n; ++i) s -= 2.0 * q[i] * arc_inv(z, o[i], o[(i + 1) % n], am[i], ol[i]);
    return s;
  }
  // Line from wing node i to circle node i, as points in the disc.
  std::vector<Cx> line(int i, double land) const {
    Cx a = w[(i + n - 1) % n], b = w[i], c = w[(i + 1) % n], e = o[i];
    double h = std::min(std::abs(b - a), std::abs(c - b)), eo = std::min(std::abs(e - o[(i + 1) % n]), std::abs(e - o[(i + n - 1) % n]));
    auto dir = [&](Cx z) { Cx g = std::conj(slope(z)); return g / std::abs(g); };
    // First step along the wing normal; at corners along the bisector.
    Cx t = (b - a) / std::abs(b - a) + (c - b) / std::abs(c - b); Cx nrm = Cx(0, -1) * t / std::abs(t);   // outward, the nodes run anticlockwise
    std::vector<Cx> L{b, b + 0.5 * h * nrm};
    double run = 0.5 * h;
    for (int s = 0; s < 4000; ++s) {
      Cx z = L.back(); double left = std::abs(z - e);
      if (left < 0.8 * eo || std::abs(z) > 1 - 0.05 * eo) break;
      double step = std::min({0.12 * (run + 2 * h), 0.08 * std::abs(1.0 - z * z), 0.35 * left, 0.6 * (1 - std::abs(z)) + 0.1 * eo});
      Cx k1 = dir(z), k2 = dir(z + 0.5 * step * k1);
      Cx k3 = dir(z + 0.75 * step * k2);
      L.push_back(z + step * (2.0 * k1 + 3.0 * k2 + 4.0 * k3) / 9.0); run += step;
    }
    // The last piece to the circle node must not run along the circle.
    while (L.size() > 3 && 1 - std::abs(L.back()) < land * std::abs(L.back() - e)) L.pop_back();
    L.push_back(e);
    return L;
  }
};

// Solves a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = r[i] for i = 0 .. n-1; closed: x[-1] = x[n-1] and x[n] = x[0].
inline void tridiagonal(const std::vector<double>& a, std::vector<double> b, const std::vector<double>& c, std::vector<Cx>& r, bool closed) {
  const int n = int(b.size()); std::vector<double> q(n), u; double g = 0, al = 0, be = 0;
  if (closed) { g = -b[0]; al = c[n - 1]; be = a[0]; b[0] -= g; b[n - 1] -= al * be / g; u.assign(n, 0); u[0] = g; u[n - 1] = al; }
  auto run = [&](auto& x) {
    double p = b[0]; x[0] /= p;
    for (int i = 1; i < n; ++i) { q[i] = c[i - 1] / p; p = b[i] - a[i] * q[i]; x[i] = (x[i] - a[i] * x[i - 1]) / p; }
    for (int i = n - 1; i-- > 0;) x[i] -= q[i + 1] * x[i + 1];
  };
  run(r);
  if (closed) { run(u); Cx f = (r[0] + be * r[n - 1] / g) / (1 + u[0] + be * u[n - 1] / g); for (int i = 0; i < n; ++i) r[i] -= f * u[i]; }
}

// Elliptic smoothing of an O-mesh z[i + n j], j = 0 .. nj-1, in the disc. Both edges stay. Conformal maps leave the equations
// unchanged, so this smooths the mesh on the shell itself. Field lines that leave closely packed wing nodes (the thin trailing
// edge) stay packed all the way out; here they spread. hold(i, j) ties a point to its first place and must be large at the wing.
// The spacing along the lines is kept, and near the outer edge the spacing of its nodes.
template <class F> void spread(std::vector<Cx>& z, int n, int nj, const F& hold, int rounds) {
  const std::vector<Cx> z0 = z; auto id = [&](int i, int j) { return size_t((i + n) % n) + size_t(n) * j; };
  std::vector<double> phi(z.size()), psi(n);
  auto pull = [](Cx a, Cx b, Cx c) { Cx d = 0.5 * (c - a); return std::clamp(-((a + c - 2.0 * b) * std::conj(d)).real() / std::norm(d), -1.5, 1.5); };
  for (int j = 1; j + 1 < nj; ++j) for (int i = 0; i < n; ++i) phi[id(i, j)] = pull(z[id(i, j - 1)], z[id(i, j)], z[id(i, j + 1)]);
  for (int i = 0; i < n; ++i) psi[i] = pull(z[id(i - 1, nj - 1)], z[id(i, nj - 1)], z[id(i + 1, nj - 1)]);
  auto terms = [&](int i, int j, double& al, double& ga, Cx& mixed, double& ps, double& k) {
    Cx a = 0.5 * (z[id(i, j + 1)] - z[id(i, j - 1)]), b = 0.5 * (z[id(i + 1, j)] - z[id(i - 1, j)]);
    al = std::norm(a); ga = std::norm(b); const double be = (a * std::conj(b)).real();
    mixed = 0.5 * be * (z[id(i + 1, j + 1)] - z[id(i - 1, j + 1)] - z[id(i + 1, j - 1)] + z[id(i - 1, j - 1)]);
    const double e = double(j) / (nj - 1); ps = psi[i] * std::pow(e, 8); k = 2 * (al + ga) * hold(i, j);
  };
  for (int it = 0; it < rounds; ++it) {
    for (int i = 0; i < n; ++i) {                      // lines from the wing out
      const int m = nj - 2; std::vector<double> A(m), B(m), C(m); std::vector<Cx> R(m);
      for (int j = 1; j <= m; ++j) {
        double al, ga, ps, k; Cx x; terms(i, j, al, ga, x, ps, k); const double ph = phi[id(i, j)];
        A[j - 1] = ga * (1 - 0.5 * ph); C[j - 1] = ga * (1 + 0.5 * ph); B[j - 1] = -2 * (al + ga) - k;
        R[j - 1] = x - k * z0[id(i, j)] - al * ((1 + 0.5 * ps) * z[id(i + 1, j)] + (1 - 0.5 * ps) * z[id(i - 1, j)]);
        if (j == 1) R[0] -= A[0] * z[id(i, 0)];
        if (j == m) R[m - 1] -= C[m - 1] * z[id(i, nj - 1)];
      }
      tridiagonal(A, B, C, R, false);
      for (int j = 1; j <= m; ++j) z[id(i, j)] = R[j - 1];
    }
    for (int j = 1; j + 1 < nj; ++j) {                  // rings
      std::vector<double> A(n), B(n), C(n); std::vector<Cx> R(n);
      for (int i = 0; i < n; ++i) {
        double al, ga, ps, k; Cx x; terms(i, j, al, ga, x, ps, k); const double ph = phi[id(i, j)];
        A[i] = al * (1 - 0.5 * ps); C[i] = al * (1 + 0.5 * ps); B[i] = -2 * (al + ga) - k;
        R[i] = x - k * z0[id(i, j)] - ga * ((1 + 0.5 * ph) * z[id(i, j + 1)] + (1 - 0.5 * ph) * z[id(i, j - 1)]);
      }
      tridiagonal(A, B, C, R, true);
      for (int i = 0; i < n; ++i) z[id(i, j)] = R[i];
    }
  }
}
}  // namespace mesh
