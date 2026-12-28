// A second multi-block layout for an airfoil: bin/oc2d <C-mesh folder> <output folder>
//   block 1  the part of the C-mesh near the section and its near wake, copied point by point
//   block 2  wraps the C-shaped edge of block 1, out to the far field
//   block 3  closes the ring behind block 1, across the wake
// Blocks 2 and 3 form one O-mesh. Three blocks meet at the two rear corners of block 1, and the rear joins
// connect i faces of block 1 to a j face of block 3, so no single-block mesh can be cut into this layout.
//
// The O-mesh is a conformal map of the outside of block 1. Symm's equation for constant-charge panels gives the
// angle of every boundary point on the unit circle; the Laurent series of the map then gives the lines to infinity.
#include <algorithm>
#include <numeric>
#include "io2d.hpp"
#include "section2d.hpp"
#include "spacing.hpp"
using namespace mesh;

namespace {
constexpr double kBackCut = 30.0 / 384, kHeight = 60.0 / 96;  // cuts, as parts of the cells in i and j
constexpr double kFar = 100;                                  // outer radius, chords
constexpr int kTerms = 600, kFine = 1500;                     // Laurent terms, samples along a line

// Solves a x = b by elimination with row pivoting; a is n x n by rows.
std::vector<double> solve(std::vector<double> a, std::vector<double> b) {
  const int n = int(b.size());
  for (int c = 0; c < n; ++c) {
    int p = c;
    for (int r = c + 1; r < n; ++r) if (std::abs(a[r * size_t(n) + c]) > std::abs(a[p * size_t(n) + c])) p = r;
    if (a[p * size_t(n) + c] == 0) throw std::runtime_error("singular panel matrix");
    if (p != c) { std::swap_ranges(&a[p * size_t(n)], &a[p * size_t(n)] + n, &a[c * size_t(n)]); std::swap(b[p], b[c]); }
    for (int r = c + 1; r < n; ++r) {
      double f = a[r * size_t(n) + c] / a[c * size_t(n) + c];
      if (f == 0) continue;
      for (int k = c; k < n; ++k) a[r * size_t(n) + k] -= f * a[c * size_t(n) + k];
      b[r] -= f * b[c];
    }
  }
  for (int r = n - 1; r >= 0; --r) {
    for (int k = r + 1; k < n; ++k) b[r] -= a[r * size_t(n) + k] * b[k];
    b[r] /= a[r * size_t(n) + r];
  }
  return b;
}

// Share of the total charge on each panel of the closed polygon p.
std::vector<double> charges(const std::vector<Cplx>& p) {
  const int n = int(p.size()), m = n + 1;
  std::vector<double> a(size_t(m) * m, 1.0), b(m, 0.0);
  for (int r = 0; r < n; ++r) {
    Cplx z = 0.5 * (p[r] + p[(r + 1) % n]);
    for (int c = 0; c < n; ++c) {  // mean of log |z - s| over panel c
      Cplx d = p[(c + 1) % n] - p[c]; double L = std::abs(d);
      Cplx w = (z - p[c]) * std::conj(d) / L;
      double u = w.real(), v = std::abs(w.imag()), q = L - u;
      auto part = [&](double t) { double g = t * t + v * v; return g > 0 ? 0.5 * t * std::log(g) - t + (v > 0 ? v * std::atan(t / v) : 0) : 0; };
      a[r * size_t(m) + c] = (part(q) + part(u)) / L;
    }
  }
  a[size_t(m) * m - 1] = 0; b[n] = 1;
  b = solve(std::move(a), std::move(b)); b.pop_back();
  for (double x : b) if (x <= 0) throw std::runtime_error("the edge of block 1 has a hollow: a panel charge is not positive");
  return b;
}
}  // namespace

int main(int argc, char** argv) try {
  if (argc != 3) { std::fputs("usage: oc2d <C-mesh folder> <output folder>\n", stderr); return 2; }
  refuse_same_folder(argv[1], argv[2]);
  Grid in = read_folder(argv[1]);
  const Block& B = in.blocks[0];
  const int w = cmesh_wake_cells(in), N = B.ni - 1, M = B.nj - 1;
  const int I0 = int(std::lround(kBackCut * N)), J0 = int(std::lround(kHeight * M)), J = M - J0;
  if (I0 >= w || J0 < 2 || J < 2) throw std::runtime_error("cuts outside the mesh");
  if (in.level == "fine" && (I0 % 6 || J0 % 6 || N % 6 || J % 6)) throw std::runtime_error("on the fine level every block size must be a multiple of 6");
  const int A = N - 2 * I0, R = 2 * J0, n = A + R;  // cells round: along the C, across the rear; total

  // Closed edge of block 1: along its top, down the rear upper or lower side to the wake line, and back up.
  std::vector<Vec3> e(n);
  std::vector<double> h(n);  // first cell of the O-mesh continues the neighbouring cell of block 1
  auto gap = [](const Vec3& a, const Vec3& b) { return std::hypot(a.x - b.x, a.z - b.z); };
  for (int i = 0; i < A; ++i) { e[i] = B.at(I0 + i, J0, 0); h[i] = gap(e[i], B.at(I0 + i, J0 - 1, 0)); }
  for (int j = 0; j < J0; ++j) {
    e[A + j] = B.at(N - I0, J0 - j, 0); h[A + j] = gap(e[A + j], B.at(N - I0 - 1, J0 - j, 0));
    e[A + J0 + j] = B.at(I0, j, 0);     h[A + J0 + j] = gap(e[A + J0 + j], B.at(I0 + 1, j, 0));
  }
  for (int pass = 0; pass < N / 12; ++pass) {  // even out the step at the two corners
    std::vector<double> o = h;
    for (int i = 0; i < n; ++i) h[i] = std::sqrt(o[i] * std::sqrt(o[(i + 1) % n] * o[(i + n - 1) % n]));
  }

  std::vector<Cplx> p(n);
  for (int i = 0; i < n; ++i) p[i] = {e[i].x, e[i].z};
  std::vector<double> q = charges(p), psi(n + 1, 0.0);
  double turn = 0;
  for (int i = 0; i < n; ++i) turn += (std::conj(p[i]) * p[(i + 1) % n]).imag();
  const double sign = turn > 0 ? 1 : -1;
  for (int i = 0; i < n; ++i) psi[i + 1] = psi[i] + sign * 2 * M_PI * q[i];

  // z = c[0] W + c[1] + c[2] / W + ..., from z taken linear in angle along each panel (c[m] belongs to W^(1-m))
  std::vector<Cplx> c(kTerms);
  for (int m = 0; m < kTerms; ++m) {
    const double k = 1 - m;
    for (int i = 0; i < n; ++i) {
      double a = psi[i], b = psi[i + 1], mid = 0.5 * (a + b), t = 0.5 * k * (b - a);
      double s0 = std::abs(t) < 1e-3 ? 1 - t * t / 6 : std::sin(t) / t, s1 = std::abs(t) < 1e-3 ? t / 3 : (std::sin(t) / t - std::cos(t)) / t;
      Cplx z0 = 0.5 * (p[i] + p[(i + 1) % n]), z1 = 0.5 * (p[(i + 1) % n] - p[i]);
      c[m] += std::abs(b - a) / (2 * M_PI) * std::polar(1.0, -k * mid) * (z0 * s0 - Cplx(0, 1) * z1 * s1);
    }
  }
  auto map = [&](Cplx W) {
    Cplx v = 1.0 / W, s = 0;
    for (int m = kTerms - 1; m >= 1; --m) s = s * v + c[m];
    return s + c[0] * W;
  };
  const double T = std::log(kFar / std::abs(c[0]));

  double shift = 0;
  std::vector<std::vector<Cplx>> ray(n, std::vector<Cplx>(J + 1));
  for (int i = 0; i < n; ++i) {
    std::vector<Cplx> z(kFine + 1); std::vector<double> s(kFine + 1, 0.0);
    Cplx miss = p[i] - map(std::polar(1.0, psi[i]));  // series against true edge; largest at the corners
    shift = std::max(shift, std::abs(miss));
    for (int a = 0; a <= kFine; ++a) {
      double x = double(a) / kFine, t = T * x * x;
      z[a] = map(std::polar(std::exp(t), psi[i])) + miss * std::exp(-6 * t);
      if (a) s[a] = s[a - 1] + std::abs(z[a] - z[a - 1]);
    }
    std::vector<double> d = geometric(h[i], s[kFine], J);
    ray[i][0] = p[i];
    for (int j = 1, a = 1; j <= J; ++j) {
      while (a < kFine && s[a] < d[j]) ++a;
      ray[i][j] = z[a - 1] + (z[a] - z[a - 1]) * std::clamp((d[j] - s[a - 1]) / (s[a] - s[a - 1]), 0.0, 1.0);
    }
  }

  Grid g; g.case_name = in.case_name; g.level = in.level; g.first_cell = in.first_cell;
  Block b1(A + 1, J0 + 1, 2), b2(A + 1, J + 1, 2), b3(R + 1, J + 1, 2);
  for (int k = 0; k < 2; ++k) {
    for (int j = 0; j <= J0; ++j) for (int i = 0; i <= A; ++i) b1.at(i, j, k) = B.at(I0 + i, j, k);
    const double y = B.at(0, 0, k).y;
    auto put = [&](Block& b, int from) {
      for (int j = 0; j <= J; ++j) for (int i = 0; i < b.ni; ++i) {
        const int a = (from + i) % n;
        b.at(i, j, k) = j ? Vec3{ray[a][j].real(), y, ray[a][j].imag()} : Vec3{e[a].x, y, e[a].z};
      }
    };
    put(b2, 0); put(b3, A);
  }
  g.blocks = {std::move(b1), std::move(b2), std::move(b3)};
  auto add = [&](const char* t, Side a, Side b = {}, bool swap = false, const char* name = "") { g.patches.push_back({t, a, b, swap, name}); };
  const int c1 = w - I0;  // wake cells left in block 1
  add("WALL", {1, JMIN, 1, 2, c1 + 1, A - c1 + 1}, {}, false, "airfoil");
  add("ONE_TO_ONE", {1, JMIN, 1, 2, 1, c1 + 1}, {1, JMIN, 1, 2, A + 1, A - c1 + 1});
  add("ONE_TO_ONE", {1, JMAX, 1, 2, 1, A + 1}, {2, JMIN, 1, 2, 1, A + 1});
  add("ONE_TO_ONE", {1, IMAX, 1, J0 + 1, 1, 2}, {3, JMIN, 1, 2, J0 + 1, 1}, true);
  add("ONE_TO_ONE", {1, IMIN, 1, J0 + 1, 1, 2}, {3, JMIN, 1, 2, J0 + 1, R + 1}, true);
  add("ONE_TO_ONE", {2, IMAX, 1, J + 1, 1, 2}, {3, IMIN, 1, J + 1, 1, 2});
  add("ONE_TO_ONE", {3, IMAX, 1, J + 1, 1, 2}, {2, IMIN, 1, J + 1, 1, 2});
  add("FARFIELD", {2, JMAX, 1, 2, 1, A + 1});
  add("FARFIELD", {3, JMAX, 1, 2, 1, R + 1});
  for (int b = 0; b < 3; ++b) for (int f : {KMIN, KMAX}) add("Symmetry-Y", {b + 1, f, 1, g.blocks[b].ni, 1, g.blocks[b].nj});
  write_folder(g, argv[2]);
  std::printf("%s: 3 blocks, %lld cells; largest shift from the smooth map to the edge %.2g chords\n", argv[2], (long long)g.cells(), shift);
} catch (const std::exception& e) { std::fprintf(stderr, "oc2d: %s\n", e.what()); return 1; }
