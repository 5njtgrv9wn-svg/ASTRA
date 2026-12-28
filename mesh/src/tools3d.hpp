// Shared by the 3-D generators: thinning to the coarse level, join checks, one-dimensional resampling helpers.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "grid.hpp"
#include "quality3d.hpp"

namespace mesh {
// Every second line in each direction; patch limits follow.
inline Grid halve(const Grid& f) {
  Grid g = f; g.level = "coarse"; g.first_cell = 2 * f.first_cell;
  for (size_t b = 0; b < f.blocks.size(); ++b) {
    const Block& B = f.blocks[b];
    if ((B.ni - 1) % 2 || (B.nj - 1) % 2 || (B.nk - 1) % 2) throw std::runtime_error("halve: odd cell count");
    g.blocks[b] = Block((B.ni + 1) / 2, (B.nj + 1) / 2, (B.nk + 1) / 2);
    Block& C = g.blocks[b];
    for (int k = 0; k < C.nk; ++k) for (int j = 0; j < C.nj; ++j) for (int i = 0; i < C.ni; ++i) C.at(i, j, k) = B.at(2 * i, 2 * j, 2 * k);
  }
  for (auto& p : g.patches) for (Side* s : {&p.a, &p.b}) for (int* v : {&s->s1, &s->e1, &s->s2, &s->e2}) {
    if (*v % 2 == 0) throw std::runtime_error("halve: patch limit not on a coarse line");
    *v = (*v + 1) / 2;
  }
  return g;
}

// Point (p, q) of a patch side, p along the face's primary direction, both counted from the start of the range.
inline const Vec3& on(const Grid& g, const Side& s, int p, int q) {
  const Block& B = g.blocks[s.block - 1];
  int u = s.s1 + (s.e1 >= s.s1 ? p : -p) - 1, v = s.s2 + (s.e2 >= s.s2 ? q : -q) - 1;
  switch (s.face) {
    case KMIN: return B.at(u, v, 0);
    case KMAX: return B.at(u, v, B.nk - 1);
    case IMIN: return B.at(0, u, v);
    case IMAX: return B.at(B.ni - 1, u, v);
    case JMIN: return B.at(v, 0, u);
    default: return B.at(v, B.nj - 1, u);
  }
}

// Joins compared bit by bit, and faces covered exactly once by area count.
inline void check_patches(const Grid& g) {
  int64_t bad = 0, joined = 0; std::vector<int64_t> cover(g.blocks.size() * 7);
  auto area = [](const Side& s) { return int64_t(std::abs(s.e1 - s.s1)) * std::abs(s.e2 - s.s2); };
  for (auto& p : g.patches) {
    cover[(p.a.block - 1) * 7 + p.a.face] += area(p.a);
    if (p.type != "ONE_TO_ONE") continue;
    cover[(p.b.block - 1) * 7 + p.b.face] += area(p.b);
    int n1 = std::abs(p.a.e1 - p.a.s1), n2 = std::abs(p.a.e2 - p.a.s2), m1 = std::abs(p.b.e1 - p.b.s1), m2 = std::abs(p.b.e2 - p.b.s2);
    if (p.swap) std::swap(m1, m2);
    if (n1 != m1 || n2 != m2) throw std::runtime_error("join sizes differ");
    for (int q = 0; q <= n2; ++q) for (int r = 0; r <= n1; ++r) {
      const Vec3 &u = on(g, p.a, r, q), &v = p.swap ? on(g, p.b, q, r) : on(g, p.b, r, q);
      ++joined; if (u.x != v.x || u.y != v.y || u.z != v.z) ++bad;
    }
  }
  for (size_t b = 0; b < g.blocks.size(); ++b) {
    const Block& B = g.blocks[b]; int64_t i = B.ni - 1, j = B.nj - 1, k = B.nk - 1, want[7] = {0, i * j, i * j, j * k, j * k, k * i, k * i};
    for (int f = 1; f < 7; ++f) if (cover[b * 7 + f] != want[f]) throw std::runtime_error("face not covered once: block " + std::to_string(b + 1) + " face " + std::to_string(f));
  }
  std::printf("joins: %lld point pairs, %lld not bit-identical; face areas all covered\n", (long long)joined, (long long)bad);
  if (bad) throw std::runtime_error("joins differ");
}

// Cell size across every join: height = cell volume / area of the shared face, on both sides. Prints the worst ratio.
inline double join_jump(const Grid& g, bool print = true) {
  double worst = 0;
  for (auto& p : g.patches) {
    if (p.type != "ONE_TO_ONE") continue;
    auto height = [&](const Side& s, int q1, int q2) {   // cell q1, q2 along the primary and secondary directions
      const Block& B = g.blocks[s.block - 1];
      int u = s.e1 >= s.s1 ? s.s1 - 1 + q1 : s.s1 - 2 - q1, v = s.e2 >= s.s2 ? s.s2 - 1 + q2 : s.s2 - 2 - q2, c[3];
      int dir = s.face <= 2 ? 2 : s.face <= 4 ? 0 : 1; bool mx = s.face % 2 == 0;
      int a = dir == 2 ? 0 : dir == 0 ? 1 : 2, b = dir == 2 ? 1 : dir == 0 ? 2 : 0;
      c[a] = u; c[b] = v; c[dir] = mx ? (dir == 0 ? B.ni : dir == 1 ? B.nj : B.nk) - 2 : 0;
      auto P = [&](int x, int y, int z) { int o[3]; o[a] = x; o[b] = y; o[dir] = mx ? 1 - z : z; return B.at(c[0] + o[0], c[1] + o[1], c[2] + o[2]); };
      Vec3 n = cross(sub(P(1, 1, 0), P(0, 0, 0)), sub(P(0, 1, 0), P(1, 0, 0)));
      double A = norm(n) / 2, h = 0;
      for (int m = 0; m < 4; ++m) h += std::abs(dot(sub(P(m & 1, m >> 1, 1), P(m & 1, m >> 1, 0)), n)) / (8 * A);
      return h;                                           // mean of the four normal distances
    };
    int n1 = std::abs(p.a.e1 - p.a.s1), n2 = std::abs(p.a.e2 - p.a.s2); double w = 0; int m1 = 0, m2 = 0;
    for (int q2 = 0; q2 < n2; ++q2) for (int q1 = 0; q1 < n1; ++q1) {
      double a = height(p.a, q1, q2), b = p.swap ? height(p.b, q2, q1) : height(p.b, q1, q2), r = std::max(a / b, b / a);
      if (r > w) { w = r; m1 = q1; m2 = q2; }
    }
    const Vec3& x = on(g, p.a, m1, m2);
    if (print) std::printf("  join %d.%d - %d.%d: largest cell-height ratio %.2f at xyz %.5g %.5g %.5g\n", p.a.block, p.a.face, p.b.block, p.b.face, w, x.x, x.y, x.z);
    worst = std::max(worst, w);
  }
  return worst;
}
}  // namespace mesh
