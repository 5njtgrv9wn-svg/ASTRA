// One-dimensional distributions used by the 3-D generators.
#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

#include "wing3d.hpp"

namespace mesh {
// n+1 points on [0, L] whose local spacing is proportional to size(s, H); H, the largest size, is solved for.
inline std::vector<double> by_size(const std::function<double(double, double)>& size, double L, int n, double smin) {
  // Integration points refined geometrically toward both ends.
  std::vector<double> q{0};
  for (double d = smin / 8; q.back() < L / 2; d = std::min(d * 1.02, L / 4000)) q.push_back(q.back() + d);
  q.back() = L / 2;
  for (size_t m = q.size() - 1; m-- > 0;) q.push_back(L - q[m]);
  std::vector<double> N(q.size());
  auto count = [&](double H) {
    for (size_t m = 1; m < q.size(); ++m) N[m] = N[m - 1] + (q[m] - q[m - 1]) / size(0.5 * (q[m] + q[m - 1]), H);
    return N.back();
  };
  double lo = smin, hi = L;
  if (count(hi) > n) throw std::runtime_error("by_size: too few points");
  for (int it = 0; it < 100; ++it) { double m = std::sqrt(lo * hi); (count(m) > n ? lo : hi) = m; }
  double T = count(hi);
  std::vector<double> s(n + 1); size_t m = 0;
  for (int i = 1; i < n; ++i) {
    double t = T * i / n;
    while (N[m + 1] < t) ++m;
    s[i] = q[m] + (q[m + 1] - q[m]) * (t - N[m]) / (N[m + 1] - N[m]);
  }
  s[n] = L;
  return s;
}

// The same distribution with n cells: every value at fraction i/n of the index range, by four-point interpolation.
inline std::vector<double> resample(const std::vector<double>& s, int n) {
  int m = int(s.size()) - 1;
  if (n == m) return s;
  std::vector<double> o(n + 1);
  for (int i = 0; i <= n; ++i) {
    double u = double(i) * m / n; int a = std::clamp(int(u) - 1, 0, m - 3);
    double t[4] = {double(a), a + 1., a + 2., a + 3.}, w[4];
    SampledWing::weights(t, u, w);
    for (int b = 0; b < 4; ++b) o[i] += w[b] * s[a + b];
  }
  o[0] = s[0]; o[n] = s[m];
  return o;
}

// Smooth step from 0 at t = 0 to 1 at t = 1.
inline double smooth01(double t) { t = std::clamp(t, 0.0, 1.0); return t * t * (3 - 2 * t); }
}  // namespace mesh
