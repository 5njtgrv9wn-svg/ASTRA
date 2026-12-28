// Moves the i lines of a 2-D C-mesh towards high sensor values (PLAN.md 6.3), same size and topology.
//   bin/adapt2d <grid folder> <sensor.bin> <output grid folder> [--ds D] [--shape FILE.bsp]
// sensor.bin: float32 per cell, i fastest. --ds: wanted streamwise spacing in chords on the FINE size
// (768 cells round the section and wake; other sizes scale it). Default 0.003.
//
//  1. Smooth the sensor in index space (3 passes in i, 10 in j of 1-2-1; `Smooth` below).
//  2. phi = 0..1: smoothstep from lo to hi, with median m, spread s and 99.5 % value t of the cells 0.03-3 chords
//     from the wall, away from both edges: lo = m + max(3 s, 0.15 (t-m)), hi = m + 0.6 (t-m). Pure noise gives 0.
//  3. On every j line, redistribute upper and lower side separately with the weight of remap2d.hpp.
//     Wake, trailing-edge and leading-edge lines stay.
//  4. Below 0.02 chord all layers share one shift, taken from phi averaged over 0.03-0.1 chord, so lines stay
//     normal to the wall; between 0.02 and 0.1 it blends into the shift of each layer. Shifts are smoothed in j.
//  5. New point = exact section point at the shifted parameter + interpolated old offset from the wall.
//  6. Points slide along each new line back to the old arc-length distribution, so a slanted line keeps its growth.
//  7. If growth, angle or volume limits fail, the shift is reduced until they hold.
#include <algorithm>
#include "io2d.hpp"
#include "section2d.hpp"
using namespace mesh;

namespace {
constexpr double kFrozen = 0.02, kFree = 0.1, kWallFrom = 0.03, kFar = 3;
constexpr double kMaxGrowth = 1.198, kAngleNear = 25, kAngleElse = 35;  // growth just inside the gate; angles stricter, so a pressure peak at the nose cannot skew the mesh

struct Quality { double growth = 0, stream = 0, near = 90, other = 90, area = 1e300; bool ok() const { return growth <= kMaxGrowth && near >= kAngleNear && other >= kAngleElse && area > 0; } };

struct Plane {  // x + i z of the k = 0 plane
  int ni, nj; std::vector<Cplx> p;
  Cplx& at(int i, int j) { return p[i + size_t(ni) * j]; }
  const Cplx& at(int i, int j) const { return p[i + size_t(ni) * j]; }
};

Quality measure(const Plane& g) {
  Quality q;
  auto ratio = [](double a, double b) { return a > b ? a / b : b / a; };
  for (int j = 0; j < g.nj; ++j) for (int i = 0; i < g.ni; ++i) {
    if (j > 0 && j + 1 < g.nj) q.growth = std::max(q.growth, ratio(std::abs(g.at(i, j + 1) - g.at(i, j)), std::abs(g.at(i, j) - g.at(i, j - 1))));
    if (i > 0 && i + 1 < g.ni) q.stream = std::max(q.stream, ratio(std::abs(g.at(i + 1, j) - g.at(i, j)), std::abs(g.at(i, j) - g.at(i - 1, j))));
    if (i + 1 == g.ni || j + 1 == g.nj) continue;
    Cplx c[4] = {g.at(i, j), g.at(i + 1, j), g.at(i + 1, j + 1), g.at(i, j + 1)};
    for (int k = 0; k < 4; ++k) {
      Cplx a = c[(k + 1) % 4] - c[k], b = c[(k + 3) % 4] - c[k], t = b * std::conj(a);
      q.area = std::min(q.area, -t.imag() / 2);  // right-handed with y: i to j turns clockwise in x-z
      double ang = std::atan2(std::abs(t.imag()), std::abs(t.real())) * 180 / M_PI;
      double& low = 3 * j < g.nj - 1 ? q.near : q.other;
      low = std::min(low, ang);
    }
  }
  return q;
}

template <class V> V lagrange4(const V* f, int n, double q) {  // f[0..n]
  int a = std::clamp(int(q) - 1, 0, n - 3); double t = q - a;
  return f[a] * (-(t - 1) * (t - 2) * (t - 3) / 6) + f[a + 1] * (t * (t - 2) * (t - 3) / 2) +
         f[a + 2] * (-t * (t - 1) * (t - 3) / 2) + f[a + 3] * (t * (t - 1) * (t - 2) / 6);
}

// Slides the points of line i along it so that arc length grows as `s0` does. The first unmoved layers stay as they are.
void respace(Plane& g, int i, const std::vector<double>& s0) {
  const int M = g.nj - 1;
  std::vector<double> s(M + 1, 0.0); std::vector<Cplx> f(M + 1);
  const Cplx p0 = g.at(i, 0);
  for (int j = 0; j <= M; ++j) f[j] = g.at(i, j) - p0;
  for (int j = 1; j <= M; ++j) s[j] = s[j - 1] + std::abs(f[j] - f[j - 1]);
  const double lnr = std::log(s[M] / s0[M]);
  for (int j = 1; j < M; ++j) {
    double goal = s0[j] * std::exp(lnr * j / M);  // spreads the change of total length evenly over the growth ratios
    int a = int(std::upper_bound(s.begin(), s.end(), goal) - s.begin()) - 1;
    a = std::clamp(a, 0, M - 1);
    double lo = a, hi = a + 1;
    for (int it = 0; it < 50; ++it) { double m = 0.5 * (lo + hi); (lagrange4(s.data(), M, m) < goal ? lo : hi) = m; }
    g.at(i, j) = p0 + lagrange4(f.data(), M, 0.5 * (lo + hi));
  }
}

// Section parameter of a wall point; the point must lie on the section.
double parameter(const Section& s, const std::vector<Cplx>& tab, Cplx p) {
  size_t b = 0;
  for (size_t k = 1; k < tab.size(); ++k) if (std::abs(tab[k] - p) < std::abs(tab[b] - p)) b = k;
  double n = double(tab.size() - 1), lo = std::max(0.0, (b - 1.0) / n), hi = std::min(1.0, (b + 1.0) / n);
  auto along = [&](double u) {
    double e = 1e-6, a = std::max(0.0, u - e), c = std::min(1.0, u + e);
    return std::real((s.point(u) - p) * std::conj(s.point(c) - s.point(a)));
  };
  for (int it = 0; it < 60; ++it) { double m = 0.5 * (lo + hi); (along(m) < 0 ? lo : hi) = m; }
  double u = 0.5 * (lo + hi);
  if (std::abs(s.point(u) - p) > 1e-10) throw std::runtime_error("a wall point is not on the section: wrong --shape or case name?");
  return u;
}
}  // namespace

int main(int argc, char** argv) try {
  if (argc < 4) { std::fputs("usage: adapt2d <grid folder> <sensor.bin> <output grid folder> [--ds D] [--shape FILE.bsp]\n", stderr); return 2; }
  std::string file; double want = 0.003;
  for (int a = 4; a < argc; ++a) {
    std::string o = argv[a];
    if (o == "--ds" && a + 1 < argc) want = std::stod(argv[++a]);
    else if (o == "--shape" && a + 1 < argc) file = argv[++a];
    else throw std::runtime_error("unknown option " + o);
  }
  if (!(want > 0)) throw std::runtime_error("--ds must be positive");
  refuse_same_folder(argv[1], argv[3]);
  Grid g = read_folder(argv[1]);
  const int w = cmesh_wake_cells(g);
  Block& B = g.blocks[0];
  const int ni = B.ni, nj = B.nj, N = ni - 1, M = nj - 1;
  const double level = 768.0 / N;  // fine cells per cell
  want *= level;
  Section sec = file.empty() && g.case_name == "naca0012" ? naca0012() : bspline_section(file.empty() ? shape_path(g.case_name, argv[0]) : file);

  std::string raw = read_text(argv[2]);
  if (raw.size() != 4 * size_t(N) * M) throw std::runtime_error("sensor.bin has " + std::to_string(raw.size()) + " bytes, the mesh needs " + std::to_string(4 * size_t(N) * M));
  std::vector<double> sen(size_t(N) * M);
  for (size_t n = 0; n < sen.size(); ++n) {
    float v; std::copy_n(raw.data() + 4 * n, 4, reinterpret_cast<char*>(&v));
    if (!std::isfinite(v)) throw std::runtime_error("sensor.bin: value " + std::to_string(n) + " is not a finite number");
    sen[n] = v;
  }

  Plane old{ni, nj, std::vector<Cplx>(size_t(ni) * nj)};
  for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) old.at(i, j) = Cplx(B.at(i, j, 0).x, B.at(i, j, 0).z);
  std::vector<Cplx> tab(20001);
  for (size_t k = 0; k < tab.size(); ++k) tab[k] = sec.point(double(k) / (tab.size() - 1));
  std::vector<double> u(ni, 0.0);
  int le = w;
  for (int i = w; i <= N - w; ++i) {
    u[i] = i == w ? 0 : i == N - w ? 1 : parameter(sec, tab, old.at(i, 0));
    if (std::abs(u[i] - sec.u_le) < std::abs(u[le] - sec.u_le)) le = i;
  }

  // 1. smooth, over the airfoil columns only
  auto S = [&](int i, int j) -> double& { return sen[i + size_t(N) * j]; };
  std::vector<double> t;
  for (int p = 0; p < 3; ++p) for (int j = 0; j < M; ++j) {
    t.assign(&S(0, j), &S(0, j) + N);
    for (int i = w; i < N - w; ++i) S(i, j) = 0.25 * (t[std::max(i - 1, w)] + 2 * t[i] + t[std::min(i + 1, N - w - 1)]);
  }
  t.resize(M);
  for (int p = 0; p < 10; ++p) for (int i = w; i < N - w; ++i) {
    for (int j = 0; j < M; ++j) t[j] = S(i, j);
    for (int j = 0; j < M; ++j) S(i, j) = 0.25 * (t[std::max(j - 1, 0)] + 2 * t[j] + t[std::min(j + 1, M - 1)]);
  }
  // 2. phi
  auto dist = [&](int i, int j) { return std::abs(0.25 * (old.at(i, j) + old.at(i + 1, j) + old.at(i, j + 1) + old.at(i + 1, j + 1)) - 0.5 * (old.at(i, 0) + old.at(i + 1, 0))); };
  std::vector<double> v;
  for (auto [a, b] : {std::pair{w, le}, std::pair{le, N - w}}) {
    int skip = (b - a) / 8;
    for (int j = 0; j < M; ++j) for (int i = a + skip; i < b - skip; ++i) { double d = dist(i, j); if (d > kWallFrom && d < kFar) v.push_back(S(i, j)); }
  }
  auto rank = [](std::vector<double>& x, double f) { auto it = x.begin() + size_t(f * double(x.size() - 1)); std::nth_element(x.begin(), it, x.end()); return *it; };
  double med = rank(v, 0.5), top = rank(v, 0.995);
  for (double& x : v) x = std::abs(x - med);
  double spread = 1.4826 * rank(v, 0.5), lo = med + std::max(3 * spread, 0.15 * (top - med)), hi = med + 0.6 * (top - med);
  bool any = hi > lo;
  std::printf("smoothed sensor: median %.4g, spread %.4g, 99.5%% value %.4g -> phi rises from %.4g to %.4g%s\n", med, spread, top, lo, hi, any ? "" : ": nothing stands out, mesh kept");
  std::vector<double> phi(sen.size(), 0.0);
  if (any) for (int j = 0; j < M; ++j) for (int i = w; i < N - w; ++i) { double x = std::clamp((S(i, j) - lo) / (hi - lo), 0.0, 1.0); phi[i + size_t(N) * j] = x * x * (3 - 2 * x); }

  // 3 + 4. shifted index q(i, j)
  std::vector<double> Q(size_t(ni) * nj);
  for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) Q[i + size_t(ni) * j] = i;
  const int sub = 8;
  if (any) for (auto [a, b] : {std::pair{w, le}, std::pair{le, N - w}}) {
    const int n = b - a;
    auto shift = [&](const std::vector<double>& f, const std::vector<double>& ds) {  // both per cell of the side
      std::vector<double> P(n * sub + 1), D(n * sub + 1);
      for (int m = 0; m <= n * sub; ++m) {
        double c = std::clamp(double(m) / sub - 0.5, 0.0, n - 1.0); int k = std::min(int(c), n - 2); double r = c - k;
        P[m] = f[k] + r * (f[k + 1] - f[k]); D[m] = (ds[k] + r * (ds[k + 1] - ds[k])) / want;
        if (m <= 4 * sub || m >= (n - 4) * sub) P[m] = D[m] = 1;  // edge spacing stays
      }
      Remap r;
      for (double A = 1;; A *= 0.85) {  // too much wanted for n cells: ask for less
        std::vector<double> E = D;
        for (double& x : E) if (x > 1) x = std::pow(x, A);
        try { r = gentlest_remap(P, E, n, sub, 1.5); break; } catch (const std::runtime_error&) { if (A < 0.05) throw; }
      }
      std::vector<double> q(n + 1);
      for (int i = 0; i <= n; ++i) q[i] = r.at(i);
      return q;
    };
    std::vector<double> f(n), ds(n);
    for (int i = 0; i < n; ++i) {
      double s = 0; int c = 0;
      for (int j = 0; j < M; ++j) { double d = dist(a + i, j); if (d > kWallFrom && d < kFree) { s += phi[a + i + size_t(N) * j]; ++c; } }
      f[i] = c ? s / c : 0; ds[i] = std::abs(old.at(a + i + 1, 0) - old.at(a + i, 0));
    }
    std::vector<double> wall = shift(f, ds);
    std::vector<std::vector<double>> q(nj);
    for (int j = 0; j < nj; ++j) {
      for (int i = 0; i < n; ++i) { f[i] = phi[a + i + size_t(N) * std::min(j, M - 1)]; ds[i] = std::abs(old.at(a + i + 1, j) - old.at(a + i, j)); }
      q[j] = *std::max_element(f.begin(), f.end()) > 0 ? shift(f, ds) : std::vector<double>();
      if (q[j].empty()) { q[j].resize(n + 1); for (int i = 0; i <= n; ++i) q[j][i] = i; }
    }
    int passes = int(128 / (level * level));
    std::vector<double> c(nj);
    for (int i = 1; i < n; ++i) {
      for (int p = 0; p < passes; ++p) {
        for (int j = 0; j < nj; ++j) c[j] = q[j][i];
        for (int j = 0; j < nj; ++j) q[j][i] = 0.25 * (c[std::max(j - 1, 0)] + 2 * c[j] + c[std::min(j + 1, M)]);
      }
    }
    for (int j = 0; j < nj; ++j) {  // one blend per layer keeps q increasing in i
      double d = std::abs(old.at(a + n / 2, j) - old.at(a + n / 2, 0));
      double x = d <= kFrozen ? 0 : std::clamp(std::log(d / kFrozen) / std::log(kFree / kFrozen), 0.0, 1.0);
      x = x * x * (3 - 2 * x);
      for (int i = 1; i < n; ++i) Q[a + i + size_t(ni) * j] = a + wall[i] + x * (q[j][i] - wall[i]);
    }
  }

  // 5 + 6. new points
  std::vector<Cplx> off(old.p.size());
  for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) off[i + size_t(ni) * j] = old.at(i, j) - old.at(i, 0);
  std::vector<double> arc(old.p.size(), 0.0);
  for (int j = 1; j < nj; ++j) for (int i = 0; i < ni; ++i) arc[i + size_t(ni) * j] = arc[i + size_t(ni) * (j - 1)] + std::abs(old.at(i, j) - old.at(i, j - 1));
  Quality before = measure(old), after;
  Plane now = old;
  double amount = any ? 1 : 0;
  for (int tries = 0; any; ++tries) {
    for (auto [a, b] : {std::pair{w, le}, std::pair{le, N - w}}) {
      for (int j = 0; j < nj; ++j) for (int i = a + 1; i < b; ++i) {
        double q = i + amount * (Q[i + size_t(ni) * j] - i);
        now.at(i, j) = q == i ? old.at(i, j) : sec.point(lagrange4(&u[a], b - a, q - a)) + lagrange4(&off[a + size_t(ni) * j], b - a, q - a);
      }
      std::vector<double> s0(nj);
      for (int i = a + 1; i < b; ++i) {
        bool moved = false;
        for (int j = 0; j < nj; ++j) {
          moved |= Q[i + size_t(ni) * j] != i;
          s0[j] = lagrange4(&arc[a + size_t(ni) * j], b - a, i + amount * (Q[i] - i) - a);
        }
        if (moved) respace(now, i, s0);
      }
    }
    after = measure(now);
    if (after.ok()) break;
    if (tries == 25) throw std::runtime_error("no shift keeps the mesh inside the quality limits");
    amount *= 0.85;
  }
  if (!any) after = before;

  double longest = 1;
  for (int j = 0; j < nj; ++j) for (int i = w; i < N - w; ++i) longest = std::max(longest, 1 + amount * (Q[i + 1 + size_t(ni) * j] - Q[i + size_t(ni) * j] - 1));
  auto show = [](const char* n, const Quality& q) { std::printf("%-7s growth %.4f, streamwise ratio %.4f, smallest angle near wall %.1f, elsewhere %.1f\n", n, q.growth, q.stream, q.near, q.other); };
  show("before", before); show("after", after);
  std::printf("shift used %.0f%%, cells elsewhere up to %.2f times longer\n", 100 * amount, longest);
  if (any) for (int side = 0; side < 2; ++side) {
    int a = side ? le : w, b = side ? N - w : le, skip = (b - a) / 8;
    for (double height : {0.0, 0.05, 0.1, 0.2, 0.3, 0.4}) {
      int j = 0;
      while (j < M - 1 && std::abs(old.at((a + b) / 2, j) - old.at((a + b) / 2, 0)) < height) ++j;
      int js = j;
      while (height == 0 && js < M - 1 && std::abs(old.at((a + b) / 2, js) - old.at((a + b) / 2, 0)) < kWallFrom) ++js;
      int m = a + skip;
      for (int i = a + skip; i < b - skip; ++i) if (S(i, js) > S(m, js)) m = i;
      if (phi[m + size_t(N) * js] < 0.5) continue;
      double x = 0.5 * (old.at(m, j) + old.at(m + 1, j)).real(); int c = a;
      for (int i = a; i < b; ++i) if (std::abs(now.at(i, j).real() + now.at(i + 1, j).real() - 2 * x) < std::abs(now.at(c, j).real() + now.at(c + 1, j).real() - 2 * x)) c = i;
      std::printf("%s side, %.2f chord from the wall, peak at x = %.3f: spacing %.5f -> %.5f\n", side ? "lower" : "upper", height, x,
                  std::abs(old.at(m + 1, j) - old.at(m, j)), std::abs(now.at(c + 1, j) - now.at(c, j)));
    }
  }
  for (int k = 0; k < 2; ++k) for (int j = 0; j < nj; ++j) for (int i = w + 1; i < N - w; ++i) { B.at(i, j, k).x = now.at(i, j).real(); B.at(i, j, k).z = now.at(i, j).imag(); }
  write_folder(g, argv[3]);
  std::printf("%s: %d x %d cells\n", argv[3], N, M);
} catch (const std::exception& e) { std::fprintf(stderr, "adapt2d: %s\n", e.what()); return 1; }
