// Local repair of a multi-block mesh by optimisation; used by genwb3d.cpp.
//
// Cells with a corner below a limit are taken with several rings of neighbours, across block joins, as one patch. The nodes on
// the outside of the patch, which include all wall, symmetry and far-field nodes, stay. The others move one by one to lower
// the sum of 1 / h(J)^2 over the cell corners, where J is the volume spanned by the three edges over the product of their
// lengths, plus the squared logarithm of every edge length over its target. The targets are the lengths before the repair,
// smoothed over parallel edges, so spacing and growth are kept. h(J) is J made positive; the amount falls round by round, so
// that folded cells unfold.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <unordered_map>
#include <vector>

#include "grid.hpp"
#include "wing3d.hpp"

namespace mesh {
class Mender {
 public:
  using Parallel = std::function<void(int, const std::function<void(int)>&)>;
  using Held = std::function<bool(int, int, int, int)>;       // nodes that must stay (block, i, j, k)
  using Wanted = std::function<double(int, int, int, int)>;   // smallest sine of a corner angle wanted in cell (block, i, j, k); negative: leave it out
  struct Options { int rings = 5, rounds = 40; double keep = 1.0, push = 1.05, most = 1e4;
    bool all = false;                                      // take every cell with a limit, not only the bad ones
    std::function<bool(int, int, int, int)> loose;         // nodes of an outer boundary whose place does not matter
    std::function<double(int, int, int, int)> spacing; double hold = 0, steady = 0;   // wanted length of the edge from node (block, i, j, k) to j + 1, and its weight;
                                                           // weight against growth above 1.18 from one such edge to the next
  };

  // splits: a cell is also bad if a tetrahedron of its splits around the four main diagonals is thinner than 5% of their mean.
  Mender(Grid& grid, Parallel p, Wanted w, Held s, bool splits_ = false) : splits(splits_), g(grid), parallel(std::move(p)), want(std::move(w)), held(std::move(s)) {}

  // Returns the number of bad cells left, or -1 if there were none to begin with.
  int run(const Options& o) {
    int before = select(o.rings, o.all); if (!before) return -1;
    loose = o.loose; links(); up.assign(ends.size(), 0); hold = o.hold; steady = o.steady; above.assign(x.size(), -1); below = above;
    if (o.spacing || o.steady > 0) for (size_t a = 0; a < x.size(); ++a) {
      const long p = at[int(a)][0]; const Block& B = g.blocks[size_t(p >> 40)]; const long q = p & ((1L << 40) - 1); const int i = int(q % B.ni), j = int(q / B.ni % B.nj), k = int(q / B.ni / B.nj);
      if (j + 1 == B.nj) continue;
      for (int e : edge[a]) { const Vec3& y = x[ends[e][ends[e][0] == int(a)]]; if (norm(sub(y, B.at(i, j + 1, k))) == 0) { if (o.spacing) up[e] = o.spacing(int(p >> 40), i, j, k); const int b = ends[e][ends[e][0] == int(a)]; above[a] = b; below[b] = int(a); } }
    }
    colours(); targets();
    mean.assign(hex.size(), 0); if (splits) for (size_t c = 0; c < hex.size(); ++c) { for (double v : tetrahedra([&](int q) -> const Vec3& { return x[hex[c][q]]; }, sign[c])) mean[c] += std::abs(v) / 24; }
    const int nodes = int(x.size()); int moving = 0; for (char c : fixed) moving += !c;
    delta = 1; weight.assign(hex.size(), 1.0);
    for (int s = 0; s < o.rounds; ++s) {
      // The barrier tightens with the worst volume left.
      double low = 1; for (int c = 0; c < int(hex.size()); ++c) for (int r = 0; r < 8; ++r) low = std::min(low, volume(c, r));
      if (low > 0) for (size_t c = 0; c < hex.size(); ++c) if (worst(c) < limit[c]) weight[c] = std::min(o.most, weight[c] * o.push);   // cells still poor count more
      keep = o.keep; const double goal = low > 0 ? 1e-3 : std::sqrt(1e-6 + 0.04 * low * low); delta = std::max(std::min(delta, goal), 0.85 * delta);
      for (auto& group : colour) {
        const int chunk = 32, many = (int(group.size()) + chunk - 1) / chunk;
        parallel(many, [&](int c) { for (int k = c * chunk; k < std::min(int(group.size()), (c + 1) * chunk); ++k) step(group[k]); });
      }
    }
    double far = 0; for (int a = 0; a < nodes; ++a) far = std::max(far, norm(sub(x[a], x0[a])));
    for (auto& [id, places] : at) for (long p : places) g.blocks[size_t(p >> 40)].p[size_t(p & ((1L << 40) - 1))] = x[id];
    int after = 0; for (size_t c = 0; c < hex.size(); ++c) after += worst(c) < limit[c];
    std::printf("mended: %d bad cells in a patch of %zu cells, %d nodes moved by at most %.3g; %d bad cells left\n", before, hex.size(), moving, far, after);
    return after;
  }

 private:
  struct Key { double a, b, c; bool operator==(const Key& k) const { return a == k.a && b == k.b && c == k.c; } };
  struct Hash { size_t operator()(const Key& k) const {
    std::uint64_t h = 0; for (double v : {k.a, k.b, k.c}) { std::uint64_t u = std::bit_cast<std::uint64_t>(v + 0.0); h = (h ^ u) * 0x9E3779B97F4A7C15ull; h ^= h >> 29; }
    return size_t(h);
  } };
  // Six times the volumes of the 24 tetrahedra (six around each main diagonal) of a cell with corners P(0..7).
  template <class F> static std::array<double, 24> tetrahedra(const F& P, double sign) {
    static constexpr int path[6][2] = {{1, 2}, {2, 4}, {4, 1}, {2, 1}, {4, 2}, {1, 4}}; std::array<double, 24> t;
    for (int o = 0; o < 4; ++o) {
      const Vec3 a = P(o), d = sub(P(o ^ 7), a); const double s = o == 0 || o == 3 ? sign : -sign;
      for (int e = 0; e < 6; ++e) t[6 * o + e] = (e < 3 ? s : -s) * dot(cross(sub(P(o ^ path[e][0]), a), sub(P(o ^ path[e][0] ^ path[e][1]), a)), d);
    }
    return t;
  }
  template <class F> static bool thin(const F& P, double sign) {
    const auto t = tetrahedra(P, sign); double sum = 0, low = 1e300; for (double v : t) { sum += v; low = std::min(low, v); }
    return low < 0.05 * sum / 24;
  }
  bool splits; std::vector<double> mean;
  std::function<bool(int, int, int, int)> loose; Grid& g; Parallel parallel; Wanted want; Held held;
  std::vector<Vec3> x, x0; std::vector<char> fixed; std::vector<std::array<int, 8>> hex; std::vector<double> limit; std::vector<double> sign;
  std::unordered_map<int, std::vector<long>> at;
  std::vector<std::vector<std::pair<int, int>>> of;       // hexahedra at a node, and its corner there
  std::vector<std::vector<int>> edge;                     // edge numbers at a node, with the other end
  std::vector<std::array<int, 2>> ends; std::vector<double> length;
  std::vector<std::vector<int>> colour; std::vector<double> want_length; std::vector<double> weight, up; std::vector<int> above, below; double hold = 0, steady = 0, delta = 1, keep = 1;

  static Vec3 add(const Vec3& a, const Vec3& b, double t) { return {a.x + t * b.x, a.y + t * b.y, a.z + t * b.z}; }
  static double jac(const Vec3& a, const Vec3& b, const Vec3& c) { return dot(cross(a, b), c) / std::sqrt(dot(a, a) * dot(b, b) * dot(c, c) + 1e-300); }
  double at_corner(int c, int q, int moved, const Vec3& y) const {
    const auto& h = hex[c]; auto P = [&](int v) -> const Vec3& { return h[v] == moved ? y : x[h[v]]; };
    const Vec3& o = P(q); const double s = ((q & 1) + (q >> 1 & 1) + (q >> 2)) % 2 ? -1 : 1;
    return s * sign[c] * jac(sub(P(q ^ 1), o), sub(P(q ^ 2), o), sub(P(q ^ 4), o));
  }
  // Quality of a corner: the sine of the smallest angle between two of its edges, or a small volume ratio, whichever is worse.
  static double grade(const Vec3& a, const Vec3& b, const Vec3& c, double s) {
    double w = 2.5 * s * jac(a, b, c);
    for (auto [p, q] : {std::pair{&a, &b}, {&b, &c}, {&c, &a}}) w = std::min(w, norm(cross(*p, *q)) / (norm(*p) * norm(*q) + 1e-300));
    return w;
  }
  double worst(size_t c) const {
    double w = 1; const auto& h = hex[c];
    for (int q = 0; q < 8; ++q) { const Vec3& o = x[h[q]]; const double s = ((q & 1) + (q >> 1 & 1) + (q >> 2)) % 2 ? -1 : 1; w = std::min(w, grade(sub(x[h[q ^ 1]], o), sub(x[h[q ^ 2]], o), sub(x[h[q ^ 4]], o), s * sign[c])); }
    if (splits && thin([&](int q) -> const Vec3& { return x[h[q]]; }, sign[c])) w = std::min(w, 0.0);
    return w;
  }

  int select(int rings, bool all) {
    // Bad cells; then rings of neighbours, found through node coordinates (joined blocks hold identical ones).
    struct Cell { int b, i, j, k; }; std::vector<std::vector<char>> in(g.blocks.size()); std::vector<Cell> cells, last; int bad = 0;
    auto corner = [&](const Block& B, int i, int j, int k, int q) -> const Vec3& { return B.at(i + (q & 1), j + (q >> 1 & 1), k + (q >> 2)); };
    std::vector<double> orient(g.blocks.size(), 1);
    for (size_t b = 0; b < g.blocks.size(); ++b) {
      const Block& B = g.blocks[b]; in[b].assign(size_t(B.ni - 1) * (B.nj - 1) * (B.nk - 1), 0); double sum = 0;
      auto value = [&](int i, int j, int k, int q) { const Vec3& o = corner(B, i, j, k, q); double s = ((q & 1) + (q >> 1 & 1) + (q >> 2)) % 2 ? -1 : 1; return s * jac(sub(corner(B, i, j, k, q ^ 1), o), sub(corner(B, i, j, k, q ^ 2), o), sub(corner(B, i, j, k, q ^ 4), o)); };
      for (int k = 0; k + 1 < B.nk; k += 3) for (int j = 0; j + 1 < B.nj; j += 3) for (int i = 0; i + 1 < B.ni; i += 3) sum += value(i, j, k, 0);
      orient[b] = sum > 0 ? 1 : -1;
      std::vector<std::vector<Cell>> found(size_t(B.nk - 1));
      parallel(B.nk - 1, [&](int k) {
        for (int j = 0; j + 1 < B.nj; ++j) for (int i = 0; i + 1 < B.ni; ++i) {
          const double lim = want(int(b), i, j, k); if (lim < 0) continue;
          double w = 1; for (int q = 0; q < 8; ++q) { const Vec3& o = corner(B, i, j, k, q); const double s = ((q & 1) + (q >> 1 & 1) + (q >> 2)) % 2 ? -1 : 1; w = std::min(w, grade(sub(corner(B, i, j, k, q ^ 1), o), sub(corner(B, i, j, k, q ^ 2), o), sub(corner(B, i, j, k, q ^ 4), o), s * orient[b])); }
          if (splits && thin([&](int q) -> const Vec3& { return corner(B, i, j, k, q); }, orient[b])) w = std::min(w, 0.0);
          if (all || w < lim) found[k].push_back({int(b), i, j, k});
        }
      });
      for (auto& f : found) for (auto& c : f) { last.push_back(c); in[b][c.i + size_t(B.ni - 1) * (c.j + size_t(B.nj - 1) * c.k)] = 1; }
    }
    bad = int(last.size()); cells = last; if (!bad) return 0;
    for (int r = 0; r < rings; ++r) {
      std::unordered_map<Key, char, Hash> seen;
      for (auto& c : last) for (int q = 0; q < 8; ++q) { const Vec3& p = corner(g.blocks[c.b], c.i, c.j, c.k, q); seen[{p.x, p.y, p.z}] = 1; }
      Vec3 lo{1e9, 1e9, 1e9}, hi{-1e9, -1e9, -1e9}; for (auto& [k, v] : seen) { lo = {std::min(lo.x, k.a), std::min(lo.y, k.b), std::min(lo.z, k.c)}; hi = {std::max(hi.x, k.a), std::max(hi.y, k.b), std::max(hi.z, k.c)}; }
      last.clear();
      for (size_t b = 0; b < g.blocks.size(); ++b) {
        const Block& B = g.blocks[b]; std::vector<std::vector<Cell>> found(static_cast<size_t>(B.nk));
        parallel(B.nk, [&](int k) {
          for (int j = 0; j < B.nj; ++j) for (int i = 0; i < B.ni; ++i) {
            const Vec3& p = B.at(i, j, k); if (p.x < lo.x || p.y < lo.y || p.z < lo.z || p.x > hi.x || p.y > hi.y || p.z > hi.z || !seen.count({p.x, p.y, p.z})) continue;
            for (int q = 0; q < 8; ++q) { int a = i - (q & 1), c = j - (q >> 1 & 1), e = k - (q >> 2); if (a >= 0 && c >= 0 && e >= 0 && a < B.ni - 1 && c < B.nj - 1 && e < B.nk - 1) found[k].push_back({int(b), a, c, e}); }
          }
        });
        for (auto& f : found) for (auto& c : f) { char& m = in[b][c.i + size_t(B.ni - 1) * (c.j + size_t(B.nj - 1) * c.k)]; if (!m) { m = 1; last.push_back(c); cells.push_back(c); } }
      }
    }
    std::unordered_map<Key, int, Hash> number;
    for (auto& c : cells) {
      const Block& B = g.blocks[c.b]; std::array<int, 8> h;
      for (int q = 0; q < 8; ++q) {
        const Vec3& p = corner(B, c.i, c.j, c.k, q); auto [it, fresh] = number.try_emplace({p.x, p.y, p.z}, int(x.size())); if (fresh) x.push_back(p);
        h[q] = it->second; const long place = (long(c.b) << 40) | long(B.id(c.i + (q & 1), c.j + (q >> 1 & 1), c.k + (q >> 2)));
        auto& v = at[h[q]]; if (std::find(v.begin(), v.end(), place) == v.end()) v.push_back(place);
      }
      hex.push_back(h); limit.push_back(std::max(0.0, want(c.b, c.i, c.j, c.k))); sign.push_back(orient[c.b]);
    }
    x0 = x; return bad;
  }
  void links() {
    const int n = int(x.size()); of.assign(n, {}); fixed.assign(n, 0); edge.assign(n, {});
    std::map<std::array<int, 4>, int> faces; std::map<std::array<int, 2>, int> num;
    for (int c = 0; c < int(hex.size()); ++c) for (int q = 0; q < 8; ++q) of[hex[c][q]].push_back({c, q});
    for (auto& h : hex) for (int m = 0; m < 3; ++m) {
      const int u = 1 << (m + 1) % 3, v = 1 << (m + 2) % 3;
      for (int s : {0, 1 << m}) { std::array<int, 4> f{h[s], h[s | u], h[s | v], h[s | u | v]}; std::sort(f.begin(), f.end()); ++faces[f]; }
      for (int s : {0, u, v, u | v}) { std::array<int, 2> e{h[s], h[s | 1 << m]}; if (e[0] > e[1]) std::swap(e[0], e[1]); auto [it, fresh] = num.try_emplace(e, int(ends.size())); if (fresh) { ends.push_back(e); edge[e[0]].push_back(it->second); edge[e[1]].push_back(it->second); } }
    }
    for (auto& [f, count] : faces) if (count == 1) {
      bool out = bool(loose);
      if (out) for (int a : f) { const long p = at[a][0]; const Block& B = g.blocks[size_t(p >> 40)]; const long q = p & ((1L << 40) - 1); out &= loose(int(p >> 40), int(q % B.ni), int(q / B.ni % B.nj), int(q / B.ni / B.nj)); }
      if (!out) for (int a : f) fixed[a] = 1;
    }
    for (auto& [id, places] : at) for (long p : places) {
      const Block& B = g.blocks[size_t(p >> 40)]; const long q = p & ((1L << 40) - 1);
      if (held(int(p >> 40), int(q % B.ni), int(q / B.ni % B.nj), int(q / B.ni / B.nj))) fixed[id] = 1;
    }
    number_ = std::move(num);
  }
  // Nodes of one colour move at the same time, so none may appear in the energy of another: they share no cell, and none of the
  // edge pairs whose growth is held.
  void colours() {
    const int n = int(x.size()); std::vector<int> tint(n, -1);
    for (int a = 0; a < n; ++a) if (!fixed[a]) {
      std::uint64_t used = 0; for (auto [c, q] : of[a]) for (int b : hex[c]) if (tint[b] >= 0) used |= std::uint64_t(1) << tint[b];
      if (steady > 0) for (auto* next : {&above, &below}) { const int b = (*next)[a], c = b < 0 ? -1 : (*next)[b]; if (c >= 0 && tint[c] >= 0) used |= std::uint64_t(1) << tint[c]; }
      int t = 0; while (used >> t & 1) ++t;
      tint[a] = t; if (int(colour.size()) <= t) colour.resize(t + 1);
      colour[t].push_back(a);
    }
  }
  std::map<std::array<int, 2>, int> number_;
  void targets() {
    const size_t m = ends.size(); std::vector<double> l(m); for (size_t e = 0; e < m; ++e) l[e] = std::log(norm(sub(x[ends[e][1]], x[ends[e][0]])) + 1e-300);
    std::vector<std::array<int, 4>> groups;
    for (auto& h : hex) for (int q = 0; q < 3; ++q) {
      const int u = 1 << (q + 1) % 3, v = 1 << (q + 2) % 3; std::array<int, 4> r; int k = 0;
      for (int s : {0, u, v, u | v}) { std::array<int, 2> e{h[s], h[s | 1 << q]}; if (e[0] > e[1]) std::swap(e[0], e[1]); r[k++] = number_[e]; }
      groups.push_back(r);
    }
    for (int it = 0; it < 8; ++it) {
      std::vector<double> s(m, 0), w(m, 0);
      for (auto& r : groups) { double a = 0.25 * (l[r[0]] + l[r[1]] + l[r[2]] + l[r[3]]); for (int e : r) { s[e] += a; w[e] += 1; } }
      for (size_t e = 0; e < m; ++e) if (!fixed[ends[e][0]] || !fixed[ends[e][1]]) l[e] = s[e] / w[e];
    }
    length.resize(m); for (size_t e = 0; e < m; ++e) length[e] = up[e] > 0 ? up[e] : std::exp(l[e]);
    want_length.resize(24 * hex.size());
    for (size_t c = 0; c < hex.size(); ++c) for (int r = 0; r < 8; ++r) for (int q = 0; q < 3; ++q) { std::array<int, 2> e{hex[c][r], hex[c][r ^ 1 << q]}; if (e[0] > e[1]) std::swap(e[0], e[1]); want_length[24 * c + 3 * r + q] = length[number_[e]]; }
  }
  // Energy of the corners at node a: with E the three edges, each divided by its target length, and D their volume,
  // |E|^2 / X^(2/3) + keep (D^2 + 1) / X, where X(D) > 0 tends to D (Garanzha et al., foldover-free maps, 2021).
  double volume(int c, int r) const {
    const double* l = &want_length[size_t(24) * c + 3 * r]; const Vec3& o = x[hex[c][r]]; const double g = ((r & 1) + (r >> 1 & 1) + (r >> 2)) % 2 ? -sign[c] : sign[c];
    return g * dot(cross(sub(x[hex[c][r ^ 1]], o), sub(x[hex[c][r ^ 2]], o)), sub(x[hex[c][r ^ 4]], o)) / (l[0] * l[1] * l[2]);
  }
  double cost(int a, const Vec3& y) const {
    double s = 0;
    for (auto [c, q] : of[a]) { double part = 0; for (int r : {q, q ^ 1, q ^ 2, q ^ 4}) {
      const auto& h = hex[c]; const double* l = &want_length[size_t(24) * c + 3 * r]; auto P = [&](int v) -> const Vec3& { return h[v] == a ? y : x[h[v]]; };
      const Vec3& o = P(r); Vec3 e[3]; for (int m = 0; m < 3; ++m) { e[m] = sub(P(r ^ 1 << m), o); e[m] = {e[m].x / l[m], e[m].y / l[m], e[m].z / l[m]}; }
      const double g = ((r & 1) + (r >> 1 & 1) + (r >> 2)) % 2 ? -sign[c] : sign[c], D = g * dot(cross(e[0], e[1]), e[2]), X = 0.5 * (D + std::sqrt(D * D + delta * delta));
      part += (dot(e[0], e[0]) + dot(e[1], e[1]) + dot(e[2], e[2])) / std::cbrt(X * X) + keep * (D * D + 1) / X;
    }
    if (splits) { const auto& h = hex[c]; for (double v : tetrahedra([&](int k) -> const Vec3& { return h[k] == a ? y : x[h[k]]; }, sign[c])) { const double t = 0.15 - v / mean[c]; if (t > 0) part += 2000 * t * t; } }
    s += weight[c] * part; }
    if (hold > 0) for (int e : edge[a]) if (up[e] > 0) { const Vec3 v = sub(y, x[ends[e][ends[e][0] == a]]); const double t = 0.5 * std::log((dot(v, v) + 1e-300) / (up[e] * up[e])); s += hold * t * t; }
    if (steady > 0) {
      auto P = [&](int v) -> const Vec3& { return v == a ? y : x[v]; };
      for (int v : {below[a], a, above[a]}) {
        if (v < 0 || above[v] < 0 || below[v] < 0) continue;
        const Vec3 p = sub(P(above[v]), P(v)), q = sub(P(v), P(below[v])); const double t = std::abs(0.5 * std::log((dot(p, p) + 1e-300) / (dot(q, q) + 1e-300))) - 0.1655;
        if (t > 0) s += steady * t * t;
      }
    }
    return s;
  }
  void step(int a) {
    // Coordinates along the three edges of the first cell, made independent and scaled by their target lengths.
    const auto [c, q] = of[a][0]; const auto& h = hex[c]; Vec3 f[3]; double len[3];
    for (int m = 0; m < 3; ++m) { f[m] = sub(x[h[q ^ 1 << m]], x[a]); std::array<int, 2> e{h[q], h[q ^ 1 << m]}; len[m] = 0; for (int k : edge[a]) if (ends[k][0] == e[1] || ends[k][1] == e[1]) len[m] = length[k]; }
    int order[3] = {0, 1, 2}; std::sort(order, order + 3, [&](int p, int r) { return len[p] > len[r]; });
    Vec3 u[3];
    for (int m = 0; m < 3; ++m) {
      Vec3 v = f[order[m]]; double w = norm(v); if (w > 0) v = {v.x / w, v.y / w, v.z / w};
      for (int k = 0; k < m; ++k) { double p = dot(v, u[k]); v = add(v, u[k], -p); }
      if (norm(v) < 1e-3) { v = m == 2 ? cross(u[0], u[1]) : std::abs(u[0].x) < 0.7 ? cross(u[0], {1, 0, 0}) : cross(u[0], {0, 1, 0}); }
      w = norm(v); u[m] = {v.x / w, v.y / w, v.z / w};
    }
    for (int m = 0; m < 3; ++m) { double l = len[order[m]]; u[m] = {u[m].x * l, u[m].y * l, u[m].z * l}; }
    const Vec3 o = x[a]; auto place = [&](const double* d) { return add(add(add(o, u[0], d[0]), u[1], d[1]), u[2], d[2]); };
    const double e = 0.01, c0 = cost(a, o); double G[3], H[3][3], p[3], m[3];
    for (int k = 0; k < 3; ++k) { double d[3] = {0, 0, 0}; d[k] = e; p[k] = cost(a, place(d)); d[k] = -e; m[k] = cost(a, place(d)); G[k] = (p[k] - m[k]) / (2 * e); H[k][k] = (p[k] - 2 * c0 + m[k]) / (e * e); }
    for (int k = 0; k < 3; ++k) for (int l = k + 1; l < 3; ++l) { double d[3] = {0, 0, 0}; d[k] = d[l] = e; H[k][l] = H[l][k] = (cost(a, place(d)) - p[k] - p[l] + c0) / (e * e); }
    const double size = std::abs(H[0][0]) + std::abs(H[1][1]) + std::abs(H[2][2]) + 1e-12;
    for (double damp = 1e-5; damp < 1e5; damp *= 10) {
      double A[3][4]; for (int k = 0; k < 3; ++k) { for (int l = 0; l < 3; ++l) A[k][l] = H[k][l] + (k == l ? damp * size : 0); A[k][3] = -G[k]; }
      bool ok = true;
      for (int k = 0; k < 3 && ok; ++k) { if (A[k][k] <= 0) { ok = false; break; } for (int r = k + 1; r < 3; ++r) { double t = A[r][k] / A[k][k]; for (int l = k; l < 4; ++l) A[r][l] -= t * A[k][l]; } }
      if (!ok) continue;
      double d[3]; for (int k = 2; k >= 0; --k) { d[k] = A[k][3]; for (int l = k + 1; l < 3; ++l) d[k] -= A[k][l] * d[l]; d[k] /= A[k][k]; }
      const double big = std::max({std::abs(d[0]), std::abs(d[1]), std::abs(d[2])}); if (big > 0.7) for (double& v : d) v *= 0.7 / big;
      const Vec3 y = place(d); if (cost(a, y) < c0) { x[a] = y; return; }
    }
  }
};
}  // namespace mesh
