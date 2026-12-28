// Smoothing of a structured surface mesh by optimisation, its nodes sliding on the surface; used by genwb3d.cpp for the fuselage.
//
// Energy at each cell corner, with E the two edges over their target lengths and D their area seen along the surface normal:
// |E|^2 / X + keep (D^2 + 1) / X, X(D) > 0 (two-dimensional form of the energy in mend3d.hpp). Target lengths are the present
// ones, smoothed along both families of lines, so the mesh evens out where it jumps. Cells with small angles count more
// round by round.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

#include "grid.hpp"
#include "wing3d.hpp"

namespace mesh {
struct Slide {
  int n = 0, nj = 0;                                  // closed in i (n nodes), open in j
  std::vector<Vec3> x, normal;
  std::vector<char> free;                             // 0 fixed, 1 slides, 2 slides in the plane y = 0
  std::function<double(const Vec3&)> scale;           // factor on the target lengths, to gather nodes where it is small
  std::function<double(const Vec3&)> longest;         // if set: upper limit of the target length along j; the rest of the line makes up for it
  std::function<double(const Vec3&)> near;            // with longest: 1 at the ends, falling to 0 away from them; keep grows by the
  double extra = 0;                                   // factor 1 + extra near, because size matters more than shape there
  std::function<void(Vec3&, Vec3&)> onto;             // puts a point back on the surface and gives the outward normal
  std::function<void(int, const std::function<void(int)>&)> parallel;
  int rounds = 60, even = 200, across = 60, again = 10; double fade = 1, order = 2; double keep = 0.5, push = 1.05, most = 50, wanted = 0.45;

  size_t id(int i, int j) const { return size_t((i + n) % n) + size_t(n) * j; }
  void run() {
    li.assign(size_t(n) * nj, 0); lj.assign(size_t(n) * nj, 0); weight.assign(size_t(n) * nj, 1);
    auto lg = [&](size_t a, size_t b) { return std::log(norm(sub(x[a], x[b])) + 1e-300); };
    for (int j = 0; j < nj; ++j) for (int i = 0; i < n; ++i) { li[id(i, j)] = lg(id(i, j), id(i + 1, j)); if (j + 1 < nj) lj[id(i, j)] = lg(id(i, j), id(i, j + 1)); }
    auto smooth = [&](std::vector<double>* l, int rows) {
      std::vector<double> o = *l;
      for (int j = 1; j < rows; ++j) for (int i = 0; i < n; ++i) {
        if (!free[id(i, j)] || (l == &li ? !free[id(i + 1, j)] : !free[id(i, j + 1)])) continue;
        const int up = j + 1 < rows ? j + 1 : j - 1;
        (*l)[id(i, j)] = 0.2 * (o[id(i, j)] + o[id(i - 1, j)] + o[id(i + 1, j)] + o[id(i, j - 1)] + o[id(i, up)]);
      }
    };
    for (int it = 0; it < even; ++it) { smooth(&li, nj); smooth(&lj, nj - 1); }
    for (double& v : li) v = std::exp(v); for (double& v : lj) v = std::exp(v);
    for (int j = 0; j < nj; ++j) for (int i = 0; i < n; ++i) if (free[id(i, j)]) { const double f = scale(x[id(i, j)]); li[id(i, j)] *= f; lj[id(i, j)] *= f; }
    if (longest) {                                    // near the ends the lengths across the lines are taken anew where the nodes are now
      gather(); const auto old = li;
      for (int j = 0; j < nj; ++j) for (int i = 0; i < n; ++i) li[id(i, j)] = lg(id(i, j), id(i + 1, j));
      for (int it = 0; it < again; ++it) smooth(&li, nj);
      for (size_t a = 0; a < li.size(); ++a) { const double w = near(x[a]); li[a] = std::exp(w * li[a] + (1 - w) * std::log(old[a])); }
    }
    kept.assign(size_t(n) * nj, keep);
    if (longest) for (size_t a = 0; a < kept.size(); ++a) kept[a] *= 1 + extra * near(x[a]);
    for (int s = 0; s < rounds; ++s) {
      delta = std::max(1e-3, 0.5 * std::pow(0.8, s));
      if (s > 10) for (int j = 0; j + 1 < nj; ++j) for (int i = 0; i < n; ++i) { double w = 1; for (int c = 0; c < 4; ++c) w = std::min(w, sine(i, j, c)); if (w < wanted) weight[id(i, j)] = std::min(most, weight[id(i, j)] * push); }
      for (int tint = 0; tint < 4; ++tint) parallel(nj, [&](int j) { if (j % 2 == tint / 2 && j) for (int i = tint % 2; i < n; i += 2) if (free[id(i, j)]) step(i, j); });
      parallel(nj, [&](int j) { if (j) for (int i = 0; i < n; ++i) if (free[id(i, j)]) { onto(x[id(i, j)], normal[id(i, j)]); if (free[id(i, j)] == 2) { x[id(i, j)].y = 0; normal[id(i, j)].y = 0; } } });
    }
  }

 private:
  // Target lengths along j kept below longest(), and the nodes moved along their lines to match: rounds of sliding do not carry
  // nodes far. Within a line the stretch is 1 near the wing and F from 0.6 on, with F such that the lengths add up to the line.
  // The limits belong to the places the nodes will take, hence the outer loop. Neighbouring lines take smoothed shifts.
  void gather() {
    std::vector<std::vector<double>> at(n, std::vector<double>(nj)), shift(n, std::vector<double>(nj));
    auto place = [&](int i, double v) {
      const auto& a = at[i]; const int j = std::clamp(int(std::upper_bound(a.begin(), a.end(), v) - a.begin()) - 1, 0, nj - 2); const double q = std::clamp((v - a[j]) / (a[j + 1] - a[j]), 0.0, 1.0);
      const Vec3 &p = x[id(i, j)], &e = x[id(i, j + 1)]; return Vec3{p.x + q * (e.x - p.x), p.y + q * (e.y - p.y), p.z + q * (e.z - p.z)};
    };
    parallel(n, [&](int i) {
      auto& a = at[i]; std::vector<double> cap(nj - 1), now(nj);
      for (int j = 0; j + 1 < nj; ++j) a[j + 1] = a[j] + norm(sub(x[id(i, j + 1)], x[id(i, j)]));
      now = a; double F = 1;
      auto length = [&](int j) {
        const double r = std::min(1.0, a[j] / 0.6), q = r * r * (3 - 2 * r), l = (1 - q) * (a[j + 1] - a[j]) + q * F * lj[id(i, j)]; return free[id(i, j)] ? l / std::pow(1 + std::pow(l / cap[j], 4), 0.25) : l;
      };
      for (int turn = 0; turn < 40; ++turn) {
        for (int j = 0; j + 1 < nj; ++j) { const Vec3 m = place(i, 0.5 * (now[j] + now[j + 1])); cap[j] = longest(m); }
        double lo = 0.2, hi = 20;
        for (int it = 0; it < 50; ++it) { F = 0.5 * (lo + hi); double sum = 0; for (int j = 0; j + 1 < nj; ++j) sum += length(j); (sum < a[nj - 1] ? lo : hi) = F; }
        double v = 0; for (int j = 0; j + 1 < nj; ++j) { v += length(j); now[j + 1] = 0.5 * (now[j + 1] + v); }
      }
      for (int j = 1; j < nj; ++j) shift[i][j] = now[j] / now[nj - 1] - a[j] / a[nj - 1];
    });
    for (int it = 0; it < across; ++it) {
      const auto o = shift;
      for (int i = 0; i < n; ++i) for (int j = 1; j + 1 < nj; ++j) {
        const double r = std::min(1.0, (at[i][nj - 1] - at[i][j]) / fade), c = 0.25 * std::pow(r, order);           // less near the last row, whose spacing it would blur
        shift[i][j] = free[id(i, j)] ? c * o[(i + n - 1) % n][j] + (1 - 2 * c) * o[i][j] + c * o[(i + 1) % n][j] : 0;
      }
    }
    parallel(n, [&](int i) {
      std::vector<Vec3> to(nj); std::vector<double> v = at[i];
      for (int j = 1; j + 1 < nj; ++j) { v[j] += shift[i][j] * at[i][nj - 1]; to[j] = place(i, v[j]); }
      for (int j = 0; j + 1 < nj; ++j) lj[id(i, j)] = std::max(v[j + 1] - v[j], 0.2 * (at[i][j + 1] - at[i][j]));
      for (int j = 1; j + 1 < nj; ++j) if (free[id(i, j)]) { x[id(i, j)] = to[j]; onto(x[id(i, j)], normal[id(i, j)]); }
    });
  }
  static Vec3 mix(const Vec3& a, const Vec3& b) { return {0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.5 * (a.z + b.z)}; }
  std::vector<double> li, lj, weight, kept; double delta = 0.1;
  void corner(int i, int j, int c, size_t& o, size_t& a, size_t& b, double& la, double& lb, double& s) const {
    const int p = c & 1, q = c >> 1; o = id(i + p, j + q); a = id(i + 1 - p, j + q); b = id(i + p, j + 1 - q); la = li[id(i, j + q)]; lb = lj[id(i + p, j)]; s = p == q ? 1 : -1;
  }
  double sine(int i, int j, int c) const {
    size_t o, a, b; double la, lb, s; corner(i, j, c, o, a, b, la, lb, s); const Vec3 u = sub(x[a], x[o]), v = sub(x[b], x[o]);
    return s * sense * dot(cross(u, v), normal[o]) / (norm(u) * norm(v) * norm(normal[o]) + 1e-300);
  }
  double cost(int i, int j, const Vec3& y) const {
    const size_t me = id(i, j); double t = 0;
    for (int dj : {-1, 0}) for (int di : {-1, 0}) {
      if (j + dj < 0 || j + dj + 1 >= nj) continue;
      double part = 0;
      for (int c = 0; c < 4; ++c) {
        size_t o, a, b; double la, lb, s; corner(i + di, j + dj, c, o, a, b, la, lb, s); if (o != me && a != me && b != me) continue;
        auto P = [&](size_t k) -> const Vec3& { return k == me ? y : x[k]; };
        const Vec3 u = sub(P(a), P(o)), v = sub(P(b), P(o)); const double D = s * sense * dot(cross(u, v), normal[o]) / (norm(normal[o]) * la * lb), X = 0.5 * (D + std::sqrt(D * D + delta * delta));
        part += (dot(u, u) / (la * la) + dot(v, v) / (lb * lb)) / X + kept[id(i + di, j + dj)] * (D * D + 1) / X;
      }
      t += weight[id(i + di, j + dj)] * part;
    }
    return t;
  }
  void step(int i, int j) {
    const size_t a = id(i, j); Vec3 N = normal[a]; const double nn = norm(N); N = {N.x / nn, N.y / nn, N.z / nn};
    Vec3 f = sub(x[id(i + 1, j)], x[id(i - 1, j)]); if (free[a] == 2) f.y = 0;
    const double p = dot(f, N); f = {f.x - p * N.x, f.y - p * N.y, f.z - p * N.z}; const double w = norm(f); f = {f.x / w, f.y / w, f.z / w}; const Vec3 h = cross(N, f);
    const double sf = std::min(li[a], li[id(i - 1, j)]), sh = lj[id(i, j ? j - 1 : 0)]; const Vec3 o = x[a];
    auto at = [&](double u, double v) { if (free[a] == 2) v = 0; return Vec3{o.x + u * sf * f.x + v * sh * h.x, o.y + u * sf * f.y + v * sh * h.y, o.z + u * sf * f.z + v * sh * h.z}; };
    auto F = [&](double u, double v) { return cost(i, j, at(u, v)); };
    const double e = 0.01, c0 = F(0, 0), a1 = F(e, 0), a2 = F(-e, 0), gu = (a1 - a2) / (2 * e), huu = (a1 - 2 * c0 + a2) / (e * e);
    double gv = 0, hvv = 1, huv = 0; if (free[a] != 2) { const double b1 = F(0, e), b2 = F(0, -e); gv = (b1 - b2) / (2 * e); hvv = (b1 - 2 * c0 + b2) / (e * e); huv = (F(e, e) - a1 - b1 + c0) / (e * e); }
    const double size = std::abs(huu) + std::abs(hvv) + 1e-12;
    for (double damp = 1e-5; damp < 1e4; damp *= 10) {
      const double A = huu + damp * size, B = hvv + damp * size, det = A * B - huv * huv; if (A <= 0 || det <= 0) continue;
      double u = -(B * gu - huv * gv) / det, v = -(A * gv - huv * gu) / det; const double big = std::max(std::abs(u), std::abs(v)); if (big > 0.4) { u *= 0.4 / big; v *= 0.4 / big; }
      const Vec3 y = at(u, v); if (cost(i, j, y) < c0) { x[a] = y; return; }
    }
  }

 public:
  double sense = 1;                                   // +1 if cross(i, j) points along the normal
};
}  // namespace mesh
