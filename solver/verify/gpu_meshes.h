// Meshes and flow states for the GPU tests and the timing program, built in memory.
#pragma once
#include <cmath>
#include "../core/solver.h"

// Box over a no-slip wall at jmin, spacing growing away from it, interior lines waved. Cut into two blocks
// along direction cut (-1: one block) after `at` cells; ends: types of imin, imax, kmin, kmax, jmax.
struct BoxSpec {
  int n[3] = {32, 32, 32}, cut = -1, at = 0;
  double size[3] = {2, 1, 1}, wave = 0.02, growth = 1.15;
  int ends[5] = {BC_FARFIELD, BC_FARFIELD, BC_SLIP_WALL, BC_SLIP_WALL, BC_FARFIELD};
};
inline Grid make_box(const BoxSpec& s) {
  std::vector<double> y{0};
  double h = 1;
  for (int j = 0; j < s.n[1]; j++) { y.push_back(y.back() + h); h *= s.growth; }
  for (double& v : y) v *= s.size[1] / y[size_t(s.n[1])];
  auto point = [&](int i, int j, int k, double* o) {
    double a = double(i) / s.n[0], b = y[size_t(j)] / s.size[1], c = double(k) / s.n[2], w = 2 * M_PI;
    double f = s.wave * std::sin(M_PI * std::sqrt(b)) * b;      // no waves on the wall and the outer face
    o[0] = s.size[0] * (a + f * std::sin(w * a) * std::cos(w * c));
    o[1] = s.size[1] * (b + f * 0.5 * std::cos(w * a + 0.4) * std::cos(w * c + 0.3));
    o[2] = s.size[2] * (c + f * std::sin(w * c) * std::cos(w * a));
  };
  Grid g;
  int nb = s.cut < 0 ? 1 : 2;
  static const int face_of[3][2] = {{3, 4}, {5, 6}, {1, 2}}, along[3][2] = {{1, 2}, {2, 0}, {0, 1}};
  for (int b = 0; b < nb; b++) {
    int lo[3] = {0, 0, 0}, n[3] = {s.n[0], s.n[1], s.n[2]};
    if (nb == 2) { if (b) { lo[s.cut] = s.at; n[s.cut] -= s.at; } else n[s.cut] = s.at; }
    Block B{};
    B.ni = n[0]; B.nj = n[1]; B.nk = n[2];
    for (int k = 0; k <= n[2]; k++) for (int j = 0; j <= n[1]; j++) for (int i = 0; i <= n[0]; i++) {
      double p[3];
      point(i + lo[0], j + lo[1], k + lo[2], p);
      B.x.push_back(p[0]); B.y.push_back(p[1]); B.z.push_back(p[2]);
    }
    for (int d = 0; d < 3; d++) for (int side = 0; side < 2; side++) {
      if (nb == 2 && d == s.cut && side != b) continue;         // the cut
      int type = d == 1 ? (side ? s.ends[4] : BC_WALL) : s.ends[(d == 2 ? 2 : 0) + side];
      Patch p{};
      p.type = type; p.block = b; p.face = face_of[d][side];
      p.r[0] = 1; p.r[1] = n[along[d][0]] + 1; p.r[2] = 1; p.r[3] = n[along[d][1]] + 1;
      p.name = bc_name(type);
      if (type == BC_WALL) g.wall_names.push_back("wall" + std::to_string(b));
      g.patches.push_back(p);
    }
    g.blocks.push_back(std::move(B));
  }
  if (nb == 2) {
    Join J{};
    for (int b = 0; b < 2; b++) {
      J.block[b] = b; J.face[b] = face_of[s.cut][b ? 0 : 1];
      const Block& B = g.blocks[size_t(b)];
      J.r[b][0] = 1; J.r[b][1] = B.n(along[s.cut][0]) + 1; J.r[b][2] = 1; J.r[b][3] = B.n(along[s.cut][1]) + 1;
    }
    g.joins.push_back(J);
  }
  check_and_link(g);
  return g;
}

inline Case box_case(double mach, double re = 2e6) {
  Case c;
  c.name = "box"; c.turbulence_model = "SSTm"; c.mach = mach; c.reynolds = re; c.incompressible = mach < 0.3;
  return c;
}

// Free stream with waves of `a` times the free-stream speed, damped at the wall, and uneven turbulence.
template <class T> void wavy_state(Solver<T>& s, double a) {
  s.initialize();
  double U = s.su.speed;
  for (auto& B : s.g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
    size_t c = size_t(B.cell(i, j, k));
    double x = 3 * s.m.c[0][c], y = 5 * s.m.c[1][c], z = 4 * s.m.c[2][c], d = std::tanh(20 * s.m.dist[c]);
    Prim<T> q = s.get(c);
    auto wave = [&](double p) { return a * std::sin(x + p) * std::cos(y + 2 * p) * std::cos(z - p); };
    if (!s.P.incompressible) q.rho = T(1 + U * U * wave(0.1));
    q.u = T(d * (double(q.u) + U * wave(0.7)));
    q.v = s.g.two_d ? T(0) : T(d * U * wave(1.3));
    q.w = T(d * (double(q.w) + U * wave(2.1)));
    q.dp = T(U * U * wave(2.9));
    q.k = T(double(q.k) * (1 + 300 * d * (1 - d)) * (1 + wave(0.4)));
    q.om = T(double(q.om) * (1 + 1 / (s.m.dist[c] + 1e-3)) * (1 + wave(1.9)));
    s.put(c, q);
  }
}

// Part [lo, hi) in k of a one-block box, as a mesh of its own. The metrics are those of the whole box, ghosts
// included, and the cut has no boundary faces: whoever uses it fills the ghost cells there.
struct BoxPart { Grid g; Metrics m; int lo = 0; };
inline BoxPart cut_box(const Grid& whole, const Metrics& wm, int lo, int hi) {
  const Block& W = whole.blocks[0];
  BoxPart o;
  o.lo = lo;
  Block B{};
  B.ni = W.ni; B.nj = W.nj; B.nk = hi - lo;
  size_t layer = size_t(W.ni + 1) * size_t(W.nj + 1), a = layer * size_t(lo), b = layer * size_t(hi + 1);
  B.x.assign(W.x.begin() + long(a), W.x.begin() + long(b));
  B.y.assign(W.y.begin() + long(a), W.y.begin() + long(b));
  B.z.assign(W.z.begin() + long(a), W.z.begin() + long(b));
  o.g.blocks.push_back(B);
  o.g.patches = whole.patches; o.g.wall_names = whole.wall_names;
  for (auto& p : o.g.patches) {
    if (p.face == 3 || p.face == 4) p.r[3] = B.nk + 1;       // (j, k)
    if (p.face == 5 || p.face == 6) p.r[1] = B.nk + 1;       // (k, i)
  }
  check_and_link(o.g);
  std::vector<BFace> keep;
  for (auto& F : o.g.bfaces) if (!(F.dir == 2 && ((F.side == 0 && lo > 0) || (F.side == 1 && hi < W.nk)))) keep.push_back(F);
  o.g.bfaces = keep;
  size_t first = size_t(W.ni + 4) * size_t(W.nj + 4) * size_t(lo), n = size_t(o.g.total);
  auto take = [&](const Arr<double>& v) { return std::vector<double>(v.begin() + long(first), v.begin() + long(first + n)); };
  for (int e = 0; e < 3; e++) {
    for (int x = 0; x < 3; x++) { o.m.s[e][x] = take(wm.s[e][x]); o.m.d[e][x] = take(wm.d[e][x]); }
    o.m.w[e] = take(wm.w[e]); o.m.c[e] = take(wm.c[e]);
  }
  o.m.vol = take(wm.vol); o.m.dist = take(wm.dist);
  return o;
}
