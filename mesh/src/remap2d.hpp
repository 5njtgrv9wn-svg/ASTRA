// Redistribution of n cells inside one line segment without moving its ends. Used by cmesh2d.hpp, adapt2d.cpp.
//
// The segment has an existing smooth spacing; q in [0, n] is the old (fractional) cell index, i the new one.
// Cell size in old cells, sigma = dq/di, comes from equidistributing the weight
//     1/sigma = (1 - phi)/S + phi * max(d, 1/S)
// phi in [0,1] says how strongly a place is wanted, d = (old spacing)/(wanted spacing), and the one number S
// (the common coarsening elsewhere) is solved so that exactly n cells are used. sigma may change by at most
// `g` per old cell, which means neighbouring new cells differ by at most a factor of about 1 + g.
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace mesh {
class Remap {
 public:
  Remap() = default;
  // phi and d hold n*sub + 1 values, at q = m/sub.
  Remap(const std::vector<double>& phi, const std::vector<double>& d, int n_, int sub_, double g) : n(n_), sub(sub_) {
    double lo = 0.2, hi = 50;
    if (cells(phi, d, hi, g) > n) throw std::runtime_error("Remap: the wanted spacing needs more cells than the line has");
    for (int it = 0; it < 45; ++it) { double S = 0.5 * (lo + hi); (cells(phi, d, S, g) > n ? lo : hi) = S; }
    cells(phi, d, hi, g); S_ = hi;
    for (double& c : C) c *= n / C.back();
  }
  double at(double i) const {  // new index -> old index
    if (i <= 0) return 0;
    if (i >= n) return n;
    size_t m = std::upper_bound(C.begin(), C.end(), i) - C.begin();
    m = std::min(std::max<size_t>(m, 1), C.size() - 1);
    return (double(m - 1) + (i - C[m - 1]) / (C[m] - C[m - 1])) / sub;
  }
  double coarsening() const { return S_; }

 private:
  int n = 0, sub = 1; double S_ = 1;
  std::vector<double> C;  // new index at the old positions
  double cells(const std::vector<double>& phi, const std::vector<double>& d, double S, double g) {
    size_t M = phi.size();
    std::vector<double> s(M), t(M);
    for (size_t m = 0; m < M; ++m) s[m] = 1 / ((1 - phi[m]) / S + phi[m] * std::max(d[m], 1 / S));
    for (size_t m = 1; m < M; ++m) s[m] = std::min(s[m], s[m - 1] + g / sub);
    for (size_t m = M - 1; m-- > 0;) s[m] = std::min(s[m], s[m + 1] + g / sub);
    for (int p = 0; p < sub * sub / 2; ++p) {  // round the corners over about one old cell
      t = s;
      for (size_t m = 1; m + 1 < M; ++m) s[m] = 0.25 * (t[m - 1] + 2 * t[m] + t[m + 1]);
    }
    C.assign(M, 0.0);
    for (size_t m = 1; m < M; ++m) C[m] = C[m - 1] + 0.5 * (1 / s[m - 1] + 1 / s[m]) / sub;
    return C.back();
  }
};

// Tries g = 0.02, 0.03, .. 0.08 and returns the first remap that fits into n cells and coarsens the rest by no more
// than S_max; if none stays below S_max, the one with the largest g that fits.
inline Remap gentlest_remap(const std::vector<double>& phi, const std::vector<double>& d, int n, int sub, double S_max = 1e9) {
  Remap best; bool found = false;
  for (int g = 2; g <= 8; ++g) {
    try { best = Remap(phi, d, n, sub, 0.01 * g); found = true; } catch (const std::runtime_error&) { continue; }
    if (best.coarsening() <= S_max) break;
  }
  if (!found) throw std::runtime_error("Remap: the wanted spacing needs more cells than the line has");
  return best;
}
}  // namespace mesh
