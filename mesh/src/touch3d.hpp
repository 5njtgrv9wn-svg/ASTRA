// Last touch on a finished mesh: a few cells near a wall whose angle is just under the limit. Used by gentail3d.cpp, level display.
//
// The nodes of such a cell and of its neighbours are moved in small trial steps, alone or with a stretch of a grid line, inside one block only, so
// joins, walls and the symmetry plane stay bit for bit. A step is kept if it lowers the sum of squared shortfalls of the angles of the
// cells around the node. It is refused if a tetrahedron of a cell loses more than half its volume, or if a ratio of neighbouring
// edges on a line through the node rises above 1.19 and above what it was.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <set>
#include <vector>

#include "grid.hpp"
#include "quality3d.hpp"

namespace mesh {
class Touch {
 public:
  using Near = std::function<bool(int, int, int)>;
  static constexpr double kNear = 20, kElse = 10, kSpare = 0.6;   // limits of the gate, and how far beyond them to aim, in degrees

  Touch(Block& b, Near n) : B(b), old(b), near(std::move(n)) {}

  // Returns the number of cells still under the limit.
  int run(const char* name) {
    std::vector<std::array<int, 3>> bad; double low = 90;
    for (int k = 0; k + 1 < B.nk; ++k) for (int j = 0; j + 1 < B.nj; ++j) for (int i = 0; i + 1 < B.ni; ++i) if (near(i, j, k)) { const double a = angle(B, i, j, k); if (a < kNear + 0.1) { bad.push_back({i, j, k}); low = std::min(low, a); } }
    if (bad.empty()) return 0;
    std::set<std::array<int, 3>> nodes; std::set<std::array<int, 3>> cells;
    for (auto& c : bad) for (int k = c[2] - 1; k <= c[2] + 2; ++k) for (int j = c[1] - 1; j <= c[1] + 2; ++j) for (int i = c[0] - 1; i <= c[0] + 2; ++i) if (i > 0 && j > 0 && k > 0 && i + 1 < B.ni && j + 1 < B.nj && k + 1 < B.nk) nodes.insert({i, j, k});
    double step = 0.2; int moves = 0;
    for (int round = 0; round < 400 && step > 1e-5; ++round) {
      int done = 0; for (auto& n : nodes) for (int w : {0, 2, 6}) for (int d = 0; d < (w ? 3 : 1); ++d) done += move(n, d, w, step);
      moves += done; if (!done) step *= 0.5;
    }
    double far = 0, high = 90; int left = 0; for (auto& n : nodes) { far = std::max(far, norm(sub(B.at(n[0], n[1], n[2]), old.at(n[0], n[1], n[2])))); for (int c = 0; c < 8; ++c) cells.insert({n[0] - (c & 1), n[1] - (c >> 1 & 1), n[2] - (c >> 2)}); }
    for (auto& c : cells) { const double a = angle(B, c[0], c[1], c[2]); if (near(c[0], c[1], c[2])) high = std::min(high, a); left += a < (near(c[0], c[1], c[2]) ? kNear : kElse); }
    std::printf("touched %s: %zu cells from %.2f deg, now %.2f deg; %zu nodes free, %d steps, moved by at most %.3g; %d cells left under the limit\n", name, bad.size(), low, high, nodes.size(), moves, far, left);
    return left;
  }

 private:
  Block& B; const Block old; Near near;

  static std::array<Vec3, 8> corners(const Block& G, int i, int j, int k) { std::array<Vec3, 8> p; for (int c = 0; c < 8; ++c) p[c] = G.at(i + (c & 1), j + (c >> 1 & 1), k + (c >> 2)); return p; }
  // Smallest angle between two edges at a corner, folded to 0..90 degrees as in check.cpp.
  static double angle(const Block& G, int i, int j, int k) {
    const auto p = corners(G, i, j, k); double low = 1;
    for (int c = 0; c < 8; ++c) for (int d = 0; d < 3; ++d) { const Vec3 u = sub(p[c ^ (1 << d)], p[c]), w = sub(p[c ^ (1 << (d + 1) % 3)], p[c]), x = cross(u, w); low = std::min(low, dot(x, x) / (dot(u, u) * dot(w, w))); }
    return std::asin(std::sqrt(low)) * 180 / M_PI;
  }
  // The 8 corner tetrahedra and the 24 of the splits around the main diagonals, times the handedness of the corner.
  static std::array<double, 32> volumes(const Block& G, int i, int j, int k) {
    const auto p = corners(G, i, j, k); std::array<double, 32> t; int n = 0;
    for (int c = 0; c < 8; ++c) { const double s = __builtin_popcount(unsigned(c)) % 2 ? -1 : 1; t[n++] = s * dot(sub(p[c ^ 1], p[c]), cross(sub(p[c ^ 2], p[c]), sub(p[c ^ 4], p[c]))); }
    for (int c : {0, 1, 2, 4}) { const double s = c ? -1 : 1; const Vec3 d = sub(p[c ^ 7], p[c]); for (int m = 0; m < 3; ++m) for (int turn : {1, 2}) { const int a = c ^ (1 << m), e = a ^ (1 << (m + turn) % 3); t[n++] = s * (turn == 1 ? 1 : -1) * dot(sub(p[a], p[c]), cross(sub(p[e], p[c]), d)); } }
    return t;
  }
  double cost(int i, int j, int k) const {
    double s = 0; for (int c = 0; c < 8; ++c) { const int a = i - (c & 1), b = j - (c >> 1 & 1), d = k - (c >> 2); const double miss = (near(a, b, d) ? kNear : kElse) + kSpare - angle(B, a, b, d); if (miss > 0) s += miss * miss; }
    return s;
  }
  static double ratio(const Block& G, std::array<int, 3> q, int d) {   // of the two edges that meet at node q along direction d
    if (q[d] <= 0 || q[d] + 1 >= (d == 0 ? G.ni : d == 1 ? G.nj : G.nk)) return 1;
    auto a = q, c = q; --a[d]; ++c[d]; const Vec3& m = G.at(q[0], q[1], q[2]); const double u = norm(sub(m, G.at(a[0], a[1], a[2]))), w = norm(sub(G.at(c[0], c[1], c[2]), m)); return std::max(u / w, w / u);
  }
  bool allowed(int i, int j, int k) const {
    for (int d = 0; d < 3; ++d) for (int o = -1; o <= 1; ++o) { std::array<int, 3> q{i, j, k}; q[d] += o; if (ratio(B, q, d) > std::max(1.19, ratio(old, q, d) * (1 + 1e-12))) return false; }
    for (int c = 0; c < 8; ++c) { const int a = i - (c & 1), b = j - (c >> 1 & 1), d = k - (c >> 2); const auto now = volumes(B, a, b, d), was = volumes(old, a, b, d); for (int n = 0; n < 32; ++n) if (now[n] < 0.5 * was[n] && !(was[n] <= 0 && now[n] >= was[n])) return false; }
    return true;
  }
  // Moves node n, and with it its neighbours along direction d with a weight that falls to zero over w nodes.
  bool move(const std::array<int, 3>& n, int d, int w, double step) {
    std::vector<std::array<int, 3>> set; std::vector<double> part; std::vector<Vec3> from; const int size[3] = {B.ni, B.nj, B.nk};
    for (int o = -w; o <= w; ++o) { auto q = n; q[size_t(d)] += o; if (q[size_t(d)] > 0 && q[size_t(d)] + 1 < size[d]) { set.push_back(q); const double r = double(o) / (w + 1); part.push_back((1 - r * r) * (1 - r * r)); from.push_back(B.at(q[0], q[1], q[2])); } }
    auto put = [&](const Vec3& v) { for (size_t m = 0; m < set.size(); ++m) { const auto& q = set[m]; const double f = part[m]; B.at(q[0], q[1], q[2]) = {from[m].x + f * v.x, from[m].y + f * v.y, from[m].z + f * v.z}; } };
    auto total = [&] { double s = 0; for (auto& q : set) s += cost(q[0], q[1], q[2]); return s; };
    auto fine = [&] { for (auto& q : set) if (!allowed(q[0], q[1], q[2])) return false; return true; };
    double best = total(); if (best == 0) return false;
    const auto [i, j, k] = n; const Vec3 e[3] = {sub(B.at(i + 1, j, k), B.at(i - 1, j, k)), sub(B.at(i, j + 1, k), B.at(i, j - 1, k)), sub(B.at(i, j, k + 1), B.at(i, j, k - 1))};
    Vec3 keep; bool hit = false;
    for (int a = -1; a <= 1; ++a) for (int b = -1; b <= 1; ++b) for (int c = -1; c <= 1; ++c) {
      if (!a && !b && !c) continue; const double s = 0.5 * step;
      const Vec3 v{s * (a * e[0].x + b * e[1].x + c * e[2].x), s * (a * e[0].y + b * e[1].y + c * e[2].y), s * (a * e[0].z + b * e[1].z + c * e[2].z)};
      put(v); const double t = total(); if (t < best * (1 - 1e-6) && fine()) { best = t; keep = v; hit = true; }
    }
    put(keep); return hit;
  }
};

// Near the wall: the first third of the cell layers, rounded up, counted from a wall face, as in check.cpp. Needs the patches.
inline int touch_up(Grid& g) {
  int left = 0;
  for (size_t b = 0; b < g.blocks.size(); ++b) {
    std::vector<Patch> w; for (auto& p : g.patches) if (p.type == "WALL" && p.a.block == int(b) + 1) w.push_back(p);
    if (w.empty()) continue;
    const std::array<int, 3> n{g.blocks[b].ni - 1, g.blocks[b].nj - 1, g.blocks[b].nk - 1};
    left += Touch(g.blocks[b], [w, n](int i, int j, int k) {
      const int c[3] = {i, j, k};
      for (auto& p : w) {
        const int a = p.a.face <= 2 ? 2 : p.a.face <= 4 ? 0 : 1, u = (a + 1) % 3, v = (a + 2) % 3;    // the layers, then the primary and the secondary direction
        const int l = p.a.face % 2 ? c[a] : n[size_t(a)] - 1 - c[a];
        if (l < (n[size_t(a)] + 2) / 3 && c[u] + 1 >= p.a.s1 && c[u] + 1 < p.a.e1 && c[v] + 1 >= p.a.s2 && c[v] + 1 < p.a.e2) return true;
      }
      return false;
    }).run(("block " + std::to_string(b + 1)).c_str());
  }
  return left;
}
}  // namespace mesh
