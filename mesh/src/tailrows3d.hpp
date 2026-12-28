// Rows of the ring round the tail, away from its surface. At the rim of the tail's cap the rows are close together, and all the
// opening between the lines of the side and those of the cap falls into one cell. Farther out the row lengths are evened: the
// logarithm of the lengths along each k line is smoothed, and the nodes slide along that line. The surface and both ends stay.
#pragma once
#include "quality3d.hpp"
#include <cmath>
#include <functional>
#include <vector>

namespace mesh {
// from: first row that may move; sigma: width of the smoothing in rows; d0, d1: distances from the tail between which it sets in; part: how much of it is done.
inline void even_rows(Block& X, int from, double sigma, double d0, double d1, double part, const std::function<void(int, const std::function<void(int)>&)>& run) {
  const int m = X.nk - 1 - from, r = int(3 * sigma) + 1; std::vector<double> g(r + 1); for (int q = 0; q <= r; ++q) g[q] = std::exp(-0.5 * q * q / (sigma * sigma));
  run(X.ni, [&](int i) {
    for (int l = 1; l < X.nj - 1; ++l) {
      std::vector<Vec3> p(m + 1); std::vector<double> s(m + 1), h(m), t(m + 1);
      for (int k = 0; k <= m; ++k) { p[k] = X.at(i, l, from + k); if (k) { s[k] = s[k - 1] + norm(sub(p[k], p[k - 1])); h[k - 1] = std::log(s[k] - s[k - 1]); } }
      for (int k = 0; k < m; ++k) {
        const double d = norm(sub(p[k], X.at(i, 0, from + k))); double w = std::clamp(std::log(d / d0) / std::log(d1 / d0), 0.0, 1.0); w = part * w * w * (3 - 2 * w);
        const double a = std::min(1.0, k / (2.0 * sigma)); w *= a * a * (3 - 2 * a);
        double sum = 0, all = 0; for (int q = -r; q <= r; ++q) { int e = k + q; if (e < 0) e = -1 - e; if (e >= m) e = 2 * m - 1 - e; sum += g[std::abs(q)] * h[std::clamp(e, 0, m - 1)]; all += g[std::abs(q)]; }
        t[k + 1] = t[k] + std::exp(h[k] + w * (sum / all - h[k]));
      }
      for (int k = 1, q = 0; k < m; ++k) { const double at = t[k] / t[m] * s[m]; while (q + 2 <= m && s[q + 1] < at) ++q; const double f = (at - s[q]) / (s[q + 1] - s[q]); X.at(i, l, from + k) = {p[q].x + f * (p[q + 1].x - p[q].x), p[q].y + f * (p[q + 1].y - p[q].y), p[q].z + f * (p[q + 1].z - p[q].z)}; }
    }
  });
}
}  // namespace mesh
