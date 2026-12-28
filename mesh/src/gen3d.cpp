// Wing meshes: bin/gen3d <case> <coarse|medium|fine> <grids root> [wing sample file]
//
// Topology (4 blocks, C-H with a filled tip):
//   1 main   C around the section in planes y = const, from the symmetry plane past the tip to the far field.
//            i: outflow, upper wake, upper surface, nose, lower surface, lower wake; j: away from the wall; k: +y.
//   Past the tip the hole left by the section is filled by three blocks standing on the tip cap (j = +y, wall at jmin):
//   2 ring   C-shaped layer just inside the section edge, i as in block 1, k inward
//   3 inner  chordwise H block inside the ring, i toward the nose, k from upper to lower
//   4 kite   wedge at the sharp trailing edge, its corner is the trailing edge itself
// No edge is collapsed anywhere.
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <thread>

#include "dist3d.hpp"
#include "grid.hpp"
#include "march3d.hpp"
#include "quality3d.hpp"
#include "roundtip3d.hpp"
#include "spacing.hpp"
#include "tools3d.hpp"
#include "wing3d.hpp"

using namespace mesh;
using Vec = std::vector<double>;

namespace {
// ---- one-dimensional distributions ----

// First cells h (five equal), then ratio r1 up to cell n1, then a constant ratio that reaches L.
Vec wall_normal(double h, double L, int n, double r1, int n1) {
  Vec s(n + 1);
  auto fill = [&](double r2) {
    double d = h; s[0] = 0;
    for (int i = 1; i <= n; ++i) {
      s[i] = s[i - 1] + d;
      if (i >= 5) d *= i < n1 ? r1 : i > n1 + 8 ? r2 : r1 + (r2 - r1) * (i - n1) / 8.0;
    }
    return s[n];
  };
  double lo = 0.8, hi = 3;
  for (int it = 0; it < 80; ++it) { double m = 0.5 * (lo + hi); (fill(m) < L ? lo : hi) = m; }
  fill(hi); s[n] = L;
  return s;
}

// ---- mesh parameters, fine level (cells); all divisible by 12 ----
struct Size { int wake = 48, side = 120, nj = 96, kin = 60, kout = 72, ring = 24, half = 12; };
constexpr double h_wall = 2.0e-6;                 // first cell, root chords (PLAN.md 6.2)
constexpr double far = 100 * M6StandIn::semispan;

constexpr double te_first = 3.0e-5;                // streamwise cell at the trailing edge, fraction of the arc

Grid build(const WingSurface& wing, const std::string& name, const std::string& level) {
  Size F, S;
  if (level == "medium") for (int Size::*m : {&Size::wake, &Size::side, &Size::nj, &Size::kin, &Size::kout, &Size::ring, &Size::half}) S.*m = F.*m * 2 / 3;
  const double tip = wing.y_tip(), h_level = h_wall * F.nj / S.nj;
  const int side = S.side, wake = S.wake, a = S.ring + S.half;   // a: cells along each kite edge
  const int ni = 2 * (side + wake) + 1, nj = S.nj + 1, nk = S.kin + S.kout + 1;

  // Streamwise, as fractions of the arc from nose to trailing edge: 0.1% at the nose, finer over the shock region.
  // At the trailing edge 0.003%: the wedge block on the tip cap is one cell thick there, so its height is
  // 0.14 x this spacing and has to match the 2e-6 cells outside. The same at every station, since lines that shift along
  // the span would twist the wall cells.
  Vec sc = resample(by_size([](double s, double H) {
    double shock = 1 - 0.35 * smooth01((s - 0.08) / 0.12) * smooth01((0.75 - s) / 0.15);
    return std::min({0.00093 + 0.15 * s, te_first + 0.21 * (1 - s), H * shock});
  }, 1, F.side, te_first), side);
  // Spanwise inside: clustered to the tip. Outside: a wall-normal distribution on the cap.
  Vec yi = resample(by_size([&](double y, double H) { return std::min(0.85 * h_wall + 0.33 * (tip - y), H); }, tip, F.kin, h_wall), S.kin);
  Vec yo = resample(wall_normal(h_wall, far, F.kout, 1.2, 42), S.kout);
  Vec y(nk);
  for (int k = 0; k <= S.kin; ++k) y[k] = yi[k];
  for (int k = 0; k <= S.kout; ++k) y[S.kin + k] = tip + yo[k];
  y[S.kin] = tip;

  // Section nodes of a station, i = wake .. ni-1-wake, by arc length.
  auto section = [&](double yy) {
    const int m = 2000; std::vector<P2> o(2 * side + 1);
    for (int sg : {1, -1}) {
      Vec L(m + 1); Vec3 p0 = wing.section(yy, 0);
      for (int q = 1; q <= m; ++q) { Vec3 p = wing.section(yy, sg * double(q) / m); L[q] = L[q - 1] + norm(sub(p, p0)); p0 = p; }
      for (int n = 0, q = 0; n <= side; ++n) {
        double t = sc[n] * L[m];
        while (q < m - 1 && L[q + 1] < t) ++q;
        // Four-point inverse interpolation keeps the spacing smooth.
        int b = std::clamp(q - 1, 0, m - 3); double w[4], u = 0;
        SampledWing::weights(&L[b], t, w);
        for (int c = 0; c < 4; ++c) u += w[c] * (b + c) / m;
        Vec3 p = wing.section(yy, n == side ? sg : sg * u);
        o[side - sg * n] = {p.x, p.z};
      }
    }
    o.back() = o.front();
    return o;
  };
  const std::vector<P2> tipsec = section(tip);

  Grid g; g.case_name = name; g.level = level; g.first_cell = h_level;
  g.blocks.resize(4);
  g.blocks[0] = Block(ni, nj, nk);
  Block& A = g.blocks[0];

  // Marching steps: finer than the mesh, so that placing the mesh points on the marched lines is accurate.
  Vec ms = wall_normal(h_wall, far, 200, 1.09, 100), step(200);
  for (int l = 0; l < 200; ++l) step[l] = ms[l + 1] - ms[l];

  // Past the tip the hole keeps the exact tip shape. Opening it up would twist the 2e-6 thick cells along its edge
  // (a doubly curved face bends by more than the cell height), which gives negative tetrahedra.
  auto plane = [&](int k) {
    std::vector<P2> c(ni), s = k == S.kin ? tipsec : section(y[k]);
    double z0 = s[0].z;
    for (int i = 0; i <= 2 * side; ++i) c[wake + i] = s[i];
    double chord = s[0].x - s[side].x, xte = s[0].x, W = tipsec[0].x + far - xte;
    double h0 = 1.1 * te_first * chord;
    Vec w = resample(geometric(h0, W, F.wake), wake);
    for (int i = 1; i <= wake; ++i) c[wake - i] = c[ni - 1 - wake + i] = {xte + w[i], z0};
    auto L = march(c, step, 1.0);
    for (int i = 0; i < ni; ++i) {
      Vec arc(L.size());
      for (size_t l = 1; l < L.size(); ++l) arc[l] = arc[l - 1] + std::hypot(L[l][i].x - L[l - 1][i].x, L[l][i].z - L[l - 1][i].z);
      double dw = i < wake ? w[wake - i] : i > ni - 1 - wake ? w[i - (ni - 1 - wake)] : 0;
      // The first cell relaxes along the wake only, and slowly: faster would skew the outer cells, and relaxing it
      // along y as well would twist them.
      double h = h_wall * std::exp(5 * std::min(1.0, dw / far));
      Vec t = resample(wall_normal(h, arc.back(), F.nj, 1.18, 52), S.nj);
      size_t l = 0;
      for (int j = 0; j < nj; ++j) {
        while (l + 2 < L.size() && arc[l + 1] < t[j]) ++l;
        double f = j == 0 ? 0 : j == nj - 1 ? 1 : (t[j] - arc[l]) / (arc[l + 1] - arc[l]);
        if (j == 0) l = 0;
        const P2 &p = L[l][i], &q = L[l + 1][i];
        A.at(i, j, k) = {p.x + f * (q.x - p.x), y[k], p.z + f * (q.z - p.z)};
      }
    }
    // Far out every plane takes the shape of the tip plane; otherwise the change of chord, magnified by the distance,
    // skews the outer cells along the span.
    if (k != S.kin) for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) {
      const Vec3& q = A.at(i, j, S.kin); Vec3& p = A.at(i, j, k); const Vec3& w0 = A.at(i, 0, S.kin);
      double b = smooth01(std::log(std::max(1e-9, std::hypot(q.x - w0.x, q.z - w0.z)) / 0.7) / std::log(40.0));
      if (b > 0) p = {p.x + b * (q.x - p.x), y[k], p.z + b * (q.z - p.z)};
    }
    for (int i = 0; i < wake; ++i) A.at(ni - 1 - i, 0, k) = A.at(i, 0, k);  // wake cut
    A.at(ni - 1 - wake, 0, k) = A.at(wake, 0, k);                           // trailing edge
  };
  {
    plane(S.kin);
    int nt = 4; std::vector<std::thread> T;
    for (int t = 0; t < nt; ++t) T.emplace_back([&, t] { for (int k = t; k < S.kin; k += nt) plane(k); });
    for (auto& t : T) t.join();
    // Past the tip every plane is the tip plane, moved out in y.
    for (int k = S.kin + 1; k < nk; ++k) for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) {
      const Vec3& p = A.at(i, j, S.kin); A.at(i, j, k) = {p.x, y[k], p.z};
    }
  }

  // ---- tip blocks: one 2-D mesh of the tip section, lifted off the cap plane by plane ----
  const int nx = side - a - S.half, nr = S.ring, m = 2 * S.half, nring = 2 * (side - a);
  // Depth from edge (0) to centre line (1). The first cell is twice the wall cell outside, whatever the local thickness;
  // the ring takes 40% of the half thickness, the inner part is nearly even.
  auto ring_part = [&](double len) { Vec r = resample(geometric(2 * h_wall / len, 1, F.ring), nr); return r; };
  auto depth = [&](double T, double last) {
    Vec fine = geometric(2 * h_wall / (0.4 * T), 1, F.ring), r = resample(fine, nr), d(a + 1);
    for (int n = 0; n <= nr; ++n) d[n] = 0.4 * r[n];
    Vec in = resample(vinokur(0.4 * (1 - fine[F.ring - 1]), last, 0.6, F.half), S.half);
    for (int n = 1; n <= S.half; ++n) d[nr + n] = 0.4 + in[n];
    d[a] = 1;
    return d;
  };
  auto edge = [&](int i) { return tipsec[i]; };               // i = 0 .. 2 side, trailing edge over the nose and back
  auto mix = [](P2 p, P2 q, double t) { return P2{p.x + t * (q.x - p.x), p.z + t * (q.z - p.z)}; };
  const double xA = edge(a).x, tA = 0.5 * (edge(a).z - edge(2 * side - a).z);
  const int nf = a + nx; const double xF = edge(nf).x, tF = 0.5 * (edge(nf).z - edge(2 * side - nf).z);
  std::vector<Vec> F_(side + 1);
  // The last step before the centre line is wider next to the kite, whose cells on the centre line would be flat otherwise.
  const double wide = std::max(0.06, 0.4 * (edge(a - 1).x - xA) / tA * S.half / F.half);
  for (int n = a; n <= nf; ++n) {
    double wa = std::exp(-std::pow((xA - edge(n).x) / (6 * tA), 2));
    F_[n] = depth(0.5 * (edge(n).z - edge(2 * side - n).z), 0.06 + (wide - 0.06) * wa);
  }
  // Column n (upper node n, lower node 2 side - n) at depth index q = 0 .. 2a from the upper edge.
  auto column = [&](int n, int q) {
    bool up = q <= a; double t = F_[n][up ? q : 2 * a - q];
    P2 e = edge(up ? n : 2 * side - n), o = edge(up ? 2 * side - n : n);
    P2 p = mix(e, mix(e, o, 0.5), t);
    double wa = std::exp(-std::pow((xA - e.x) / (4 * tA), 2)), wf = std::exp(-std::pow((e.x - xF) / (3 * tF), 2));
    // Near the kite the columns bend forward; near the nose they lean aft through the ring, then turn forward again,
    // so that the corners where three blocks meet get angles near 120 degrees.
    double nose = t < 0.4 ? t / 0.4 : 1 - 0.8 * std::sin(M_PI / 2 * (t - 0.4) / 0.6);
    p.x += -0.45 * tA * std::pow(t, 1.6) * wa + 0.23 * tF * nose * wf;
    return p;
  };
  std::vector<P2> ring((nring + 1) * (nr + 1)), inner((nx + 1) * (m + 1)), kite((a + 1) * (a + 1));
  for (int i = 0; i <= nring; ++i) for (int q = 0; q <= nr; ++q) {
    P2& p = ring[i + (nring + 1) * q];
    if (i <= nx) p = column(a + i, q);
    else if (i >= nx + m) p = column(a + nring - i, 2 * a - q);
    else {
      P2 e = edge(a + i), o = column(nf, nr + i - nx);
      p = q == 0 ? e : q == nr ? o : mix(e, o, ring_part(std::hypot(o.x - e.x, o.z - e.z))[q]);
    }
  }
  for (int i = 0; i <= nx; ++i) for (int q = 0; q <= m; ++q) inner[i + (nx + 1) * q] = column(a + i, nr + q);
  {
    // Folded along the wedge's centre line: line p leaves the upper edge at node p, square to it, meets line q = p of the
    // lower edge on the centre line, and line q then runs on toward the ring. Only the corner cell sees the edge angle.
    for (int n = 0; n <= a; ++n) {
      Vec t{0};
      double T = 0.5 * (edge(n).z - edge(2 * side - n).z);
      if (n) {
        // Close to the trailing edge the last step before the centre line must keep up with the streamwise spacing,
        // or the cells on the centre line become flat.
        double dr = std::hypot(edge(n - 1).x - edge(n).x, edge(n - 1).z - edge(n).z), w = std::pow(double(n) / a, 4);
        t = resample(depth(std::max(T, 0.5 * tA), wide), n);
        if (n > 1) {
          double last = std::clamp(0.5 * dr / T, 1 - t[n - 1], 0.85);
          Vec v = vinokur(std::min(2 * h_level / T, 0.9 * (1 - last) / (n - 1)), last, 1, n);
          for (int q = 0; q <= n; ++q) t[q] = w * t[q] + (1 - w) * v[q];
        }
      }
      for (int q = 0; q <= n; ++q) for (bool up : {true, false}) {
        P2 e = edge(up ? n : 2 * side - n), o = edge(up ? 2 * side - n : n);
        P2 x = mix(e, mix(e, o, 0.5), t[q]);
        x.x -= 0.45 * T * std::pow(t[q], 1.6);
        if (n == a) x = column(a, up ? q : 2 * a - q);
        if (q == n && !up) break;                                // the centre line is set once
        (up ? kite[n + (a + 1) * q] : kite[q + (a + 1) * n]) = x;
      }
    }
  }
  const int nJ = S.kout + 1;
  auto lift = [&](Block& B, const std::vector<P2>& c, int n1, int n2) {
    B = Block(n1, nJ, n2);
    for (int q = 0; q < n2; ++q) for (int j = 0; j < nJ; ++j) for (int i = 0; i < n1; ++i) {
      P2 p = c[i + size_t(n1) * q]; double d = y[S.kin + j] - tip;
      double yy = y[S.kin + j] + (wing.cap(p.x, p.z) - tip) * (1 - smooth01(d / 0.5));
      B.at(i, j, q) = {p.x, yy, p.z};
    }
  };
  lift(g.blocks[1], ring, nring + 1, nr + 1);
  lift(g.blocks[2], inner, nx + 1, m + 1);
  lift(g.blocks[3], kite, a + 1, a + 1);

  // ---- boundary conditions and joins ----
  const int K = S.kin + 1, iu = wake + 1, il = ni - wake;    // 1-based: tip plane, upper and lower trailing edge
  auto bc = [&](const char* type, Side s, const char* wall = "") { g.patches.push_back({type, s, {}, false, wall}); };
  auto join = [&](Side s, Side t, bool swap) { g.patches.push_back({"ONE_TO_ONE", s, t, swap, ""}); };
  bc("WALL", {1, JMIN, 1, K, iu, il}, "wing");
  for (int b = 2; b <= 4; ++b) bc("WALL", {b, JMIN, 1, g.blocks[b - 1].nk, 1, g.blocks[b - 1].ni}, "wing_tip");
  bc("Symmetry-Y", {1, KMIN, 1, ni, 1, nj});
  bc("FARFIELD", {1, KMAX, 1, ni, 1, nj});
  bc("FARFIELD", {1, IMIN, 1, nj, 1, nk});
  bc("FARFIELD", {1, IMAX, 1, nj, 1, nk});
  bc("FARFIELD", {1, JMAX, 1, nk, 1, ni});
  for (int b = 2; b <= 4; ++b) bc("FARFIELD", {b, JMAX, 1, g.blocks[b - 1].nk, 1, g.blocks[b - 1].ni});
  join({1, JMIN, 1, nk, 1, iu}, {1, JMIN, 1, nk, ni, il}, false);                          // wake cut
  join({1, JMIN, K, nk, iu, iu + a}, {4, KMIN, 1, a + 1, 1, nJ}, true);                    // upper kite edge
  join({1, JMIN, K, nk, iu + a, il - a}, {2, KMIN, 1, nring + 1, 1, nJ}, true);            // section edge
  join({1, JMIN, K, nk, il - a, il}, {4, IMIN, 1, nJ, a + 1, 1}, false);                   // lower kite edge
  join({4, IMAX, 1, nJ, 1, nr + 1}, {2, IMIN, 1, nJ, 1, nr + 1}, false);
  join({4, IMAX, 1, nJ, nr + 1, a + 1}, {3, IMIN, 1, nJ, 1, S.half + 1}, false);
  join({4, KMAX, 1, nr + 1, 1, nJ}, {2, IMAX, 1, nJ, 1, nr + 1}, true);
  join({4, KMAX, nr + 1, a + 1, 1, nJ}, {3, IMIN, 1, nJ, m + 1, S.half + 1}, true);
  join({2, KMAX, 1, nx + 1, 1, nJ}, {3, KMIN, 1, nx + 1, 1, nJ}, false);
  join({2, KMAX, nx + 1, nx + m + 1, 1, nJ}, {3, IMAX, 1, nJ, 1, m + 1}, true);
  join({2, KMAX, nx + m + 1, nring + 1, 1, nJ}, {3, KMAX, nx + 1, 1, 1, nJ}, false);
  return g;
}

void report(const Grid& g) {
  std::printf("%s %s: %lld cells in %zu blocks\n", g.case_name.c_str(), g.level.c_str(), (long long)g.cells(), g.blocks.size());
  const Side w = g.patches[0].a;                         // wing patch: k range, then i range
  const Block& A = g.blocks[0];
  const int nk = w.e1 - 1, i0 = w.s2 - 1, i1 = w.e2 - 1, jn = (A.nj - 1) * 9 / 16, kn = (A.nk - 1 - nk) * 7 / 12;
  // Near wall: the inner 9/16 of the j lines over the wing (about 0.03 root chords), and the same idea on the cap.
  quality(g, [&](int b, int i, int j, int k) { return b == 0 ? j < jn && i >= i0 && i < i1 && k < nk + kn : j < kn; });
  growth(g, "wing, normal, boundary layer", 0, 1, i0, i1, 0, jn, 0, nk);
  growth(g, "wing, normal, all", 0, 1, i0, i1, 0, A.nj - 1, 0, nk);
  growth(g, "wing surface, streamwise", 0, 0, i0, i1, 0, 0, 0, nk);
  growth(g, "wing surface, spanwise", 0, 2, i0, i1, 0, 0, 0, nk);
  growth(g, "past tip, spanwise, near cap", 0, 2, i0, i1, 0, 0, nk, nk + kn);
  growth(g, "past tip, spanwise, all", 0, 2, i0, i1, 0, 0, nk, A.nk - 1);
  growth(g, "wake, streamwise", 0, 0, 0, i0, 0, 0, 0, nk);
}
// The real ONERA M6 with its round cap: roundtip3d.hpp.
int round_tip(const std::string& name, const std::string& level, const std::string& shape, const std::string& root) {
  auto t0 = std::chrono::steady_clock::now();
  Grid g = roundtip::Builder(shape, level, name == "onera_m6_shock").build();
  std::printf("%s %s: %lld cells\n", name.c_str(), level.c_str(), (long long)g.cells());
  for (auto& b : g.blocks) std::printf("  block %d x %d x %d\n", b.ni - 1, b.nj - 1, b.nk - 1);
  {                                                     // streamwise cells on the upper surface, in chords
    const Block& A = g.blocks[0]; const Side w = g.patches[0].a; const int i0 = w.s2 - 1, i1 = (w.s2 + w.e2) / 2 - 1;
    for (int k = 0; k < w.e1; k += (w.e1 - 1) / 8) {
      const double xl = A.at(i1, 0, k).x, c = A.at(i0, 0, k).x - xl; double least = 1, most = 0, at = 0, jump = 0;
      for (int i = i0; i < i1; ++i) { double x = (A.at(i, 0, k).x + A.at(i + 1, 0, k).x) / 2 - xl, d = (A.at(i, 0, k).x - A.at(i + 1, 0, k).x) / c;
        if (x < 0.15 * c || x > 0.8 * c) continue;
        double e = (A.at(i + 1, 0, k).x - A.at(i + 2, 0, k).x) / c; jump = std::max({jump, d / e, e / d});
        if (d < least) { least = d; at = x / c; } most = std::max(most, d); }
      std::printf("  span %.3f: cells 0.15-0.8 chord from %.4f (at %.3f) to %.4f, growth %.3f\n", A.at(i0, 0, k).y / A.at(i0, 0, w.e1 - 1).y, least, at, most, jump);
    }
  }
  check_patches(g);
  join_jump(g);
  if (g.cells() >= 5000000) throw std::runtime_error("over the 5 M cell limit");
  std::string dir = write_grid(g, root);
  // One place where the geometry sets the angle: the cap cell in the corner of the sharp trailing edge at the tip.
  // It opens to more than the limit with the hole; only the layers that are still below it are listed.
  const Block& B = g.blocks[3]; int last = 0;
  for (int j = 0; j < B.nj; ++j) {
    Vec3 u = sub(B.at(1, j, 0), B.at(0, j, 0)), v = sub(B.at(0, j, 1), B.at(0, j, 0));
    if (std::atan2(norm(cross(u, v)), dot(u, v)) * 180 / M_PI < 20) last = j + 1;
  }
  last = std::min(last, (B.nj + 1) / 3);           // farther out bin/check asks for 10 degrees, which needs no excuse
  std::ofstream(dir + "/exceptions.txt") << "4 1 1 1 " << last << " 1 1 "
      << "corner cell of the tip cap at the sharp trailing edge; its angle is the 14.1 degree edge angle of the tip section\n";
  std::printf("written to %s in %.1f s\n", dir.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  return 0;
}
}  // namespace

int main(int argc, char** argv) try {
  if (argc < 4) { std::cerr << "usage: gen3d <m6_standin|onera_m6|onera_m6_shock> <coarse|medium|fine> <grids root> [wing sample file, or .bsp file for onera_m6]\n"; return 2; }
  std::string name = argv[1], level = argv[2];
  const bool real = name == "onera_m6" || name == "onera_m6_shock";       // _shock: cells gathered at the shocks
  if (!real && level != "coarse" && level != "medium" && level != "fine") throw std::runtime_error("unknown level " + level);
  std::unique_ptr<WingSurface> wing;
  if (real) {}
  else if (argc > 4) wing = std::make_unique<SampledWing>(argv[4]);
  else if (name == "m6_standin") wing = std::make_unique<M6StandIn>();
  else throw std::runtime_error("no built-in geometry for " + name + "; give a wing sample file");
  auto t0 = std::chrono::steady_clock::now();
  if (real) return round_tip(name, level, argc > 4 ? argv[4] : "model/shapes/onera_m6.bsp", argv[3]);
  Grid g = build(*wing, name, level);
  if (level == "coarse") g = halve(g);
  if (name == "m6_standin") std::printf("STAND-IN GEOMETRY: M6-like planform with NACA 0012 sections. This is not the ONERA M6.\n");
  report(g);
  check_patches(g);
  join_jump(g);
  if (g.cells() >= 4800000) throw std::runtime_error("over the 4.8 M cell limit");
  std::string dir = write_grid(g, argv[3]);
  // For bin/check: the one place where the geometry itself sets the angle.
  std::ofstream(dir + "/exceptions.txt") << "4 1 1 1 " << g.blocks[3].nj - 1 << " 1 1 "
      << "corner cell of the tip cap at the sharp trailing edge; its angle is the edge angle of the section\n";
  if (name == "m6_standin" && argc == 4)
    std::ofstream(dir + "/STAND-IN.txt") << "Stand-in geometry: M6-like planform with NACA 0012 sections and a flat tip. This is NOT the ONERA M6.\n"
                                            "Do not compare results on this mesh with ONERA M6 data.\n";
  std::printf("written to %s in %.1f s\n", dir.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
} catch (const std::exception& e) { std::cerr << "gen3d: " << e.what() << '\n'; return 1; }
