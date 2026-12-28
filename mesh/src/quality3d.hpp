// The 3-D generator's own quick quality report. The gate itself is bin/check, written separately.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "grid.hpp"

namespace mesh {
inline Vec3 sub(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }

struct Worst { double v = 1e300; int b = 0, i = 0, j = 0, k = 0; Vec3 p; };

// near(block, i, j, k) says whether a cell is in the near-wall region.
template <class F> void quality(const Grid& g, F near) {
  for (size_t b = 0; b < g.blocks.size(); ++b) {
    const Block& B = g.blocks[b];
    int64_t neg_tet = 0, neg_vol = 0, n20 = 0, n10 = 0;
    Worst wn, wf, wv; double maxang = 0;
    for (int k = 0; k + 1 < B.nk; ++k) for (int j = 0; j + 1 < B.nj; ++j) for (int i = 0; i + 1 < B.ni; ++i) {
      std::array<Vec3, 8> p;
      for (int c = 0; c < 8; ++c) p[c] = B.at(i + (c & 1), j + (c >> 1 & 1), k + (c >> 2));
      double vmin = 1e300, a0 = 180;
      for (int c = 0; c < 8; ++c) {
        Vec3 e[3]; int sg = 1;
        for (int d = 0; d < 3; ++d) { e[d] = sub(p[c ^ (1 << d)], p[c]); if (c >> d & 1) sg = -sg; }
        double v = sg * dot(cross(e[0], e[1]), e[2]) / 6; vmin = std::min(vmin, v);
        for (int d = 0; d < 3; ++d) {
          const Vec3 &u = e[d], &w = e[(d + 1) % 3];
          double a = std::atan2(norm(cross(u, w)), dot(u, w)) * 180 / M_PI;
          a0 = std::min(a0, a); maxang = std::max(maxang, a);
        }
      }
      // Cuts into six tetrahedra around the diagonals 0-7 and 1-6: opposite faces are cut along parallel lines, so a thin
      // cell on a curved wall is not failed for being curved. The volume with bilinear faces is close to their mean.
      auto tet = [&](int a, int b1, int c1, int d1) { return dot(cross(sub(p[b1], p[a]), sub(p[c1], p[a])), sub(p[d1], p[a])) / 6; };
      static const int r0[7] = {1, 3, 2, 6, 4, 5, 1}, r1[7] = {0, 4, 5, 7, 3, 2, 0};
      double vol = 0;
      for (int m = 0; m < 6; ++m) {
        double u = tet(0, r0[m], r0[m + 1], 7), w = tet(1, r1[m], r1[m + 1], 6);
        vol += (u + w) / 2; vmin = std::min({vmin, u, w});
      }
      if (vmin <= 0) ++neg_tet;
      if (vol <= 0) ++neg_vol;
      bool nw = near(int(b), i, j, k);
      auto upd = [&](Worst& w, double v) { if (v < w.v) w = {v, int(b), i, j, k, p[0]}; };
      upd(nw ? wn : wf, a0); upd(wv, vmin);
      if (nw && a0 < 20) ++n20;
      if (!nw && a0 < 10) ++n10;
    }
    std::printf("block %zu  %d x %d x %d  cells %lld\n", b + 1, B.ni - 1, B.nj - 1, B.nk - 1, (long long)B.cells());
    std::printf("  negative cells %lld, cells with any tetrahedron <= 0: %lld, largest angle %.2f\n", (long long)neg_vol, (long long)neg_tet, maxang);
    auto pr = [](const char* n, const Worst& w) { if (w.v < 1e299) std::printf("  %s %.4g at cell (%d,%d,%d) xyz %.5g %.5g %.5g\n", n, w.v, w.i + 1, w.j + 1, w.k + 1, w.p.x, w.p.y, w.p.z); };
    pr("smallest angle near wall", wn); pr("smallest angle elsewhere", wf); pr("smallest tetrahedron", wv);
    std::printf("  near-wall cells under 20 deg: %lld, other cells under 10 deg: %lld\n", (long long)n20, (long long)n10);
  }
}

// Largest ratio of neighbouring cell sizes along direction dir (0 i, 1 j, 2 k) inside a box of cells (0-based, half open).
inline void growth(const Grid& g, const char* what, int b, int dir, int i0, int i1, int j0, int j1, int k0, int k1) {
  const Block& B = g.blocks[b]; Worst w; w.v = 0; double first0 = 1e300, first1 = 0, hmax = 0;
  int lo[3] = {i0, j0, k0}, hi[3] = {i1, j1, k1};
  for (int k = k0; k < k1 + (dir != 2); ++k) for (int j = j0; j < j1 + (dir != 1); ++j) for (int i = i0; i < i1 + (dir != 0); ++i) {
    int q[3] = {i, j, k}, d[3] = {0, 0, 0}; d[dir] = 1;
    auto P = [&](int s) { return B.at(i + s * d[0], j + s * d[1], k + s * d[2]); };
    double a = norm(sub(P(1), P(0))); hmax = std::max(hmax, a);
    if (q[dir] == lo[dir]) { first0 = std::min(first0, a); first1 = std::max(first1, a); }
    if (q[dir] + 1 < hi[dir]) { double c = norm(sub(P(2), P(1))), r = std::max(a / c, c / a); if (r > w.v) w = {r, b, i, j, k, P(1)}; }
  }
  std::printf("%-34s growth %.3f at (%d,%d,%d) xyz %.4g %.4g %.4g; first cell %.4g..%.4g; largest cell %.4g\n",
              what, w.v, w.i + 1, w.j + 1, w.k + 1, w.p.x, w.p.y, w.p.z, first0, first1, hmax);
}
}  // namespace mesh
