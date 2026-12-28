// Hyperbolic marching of one C-shaped grid plane (x, z) away from a wall + wake-cut curve,
// after Steger and Chaussee: orthogonality and cell area as the two equations, implicit in i, with added smoothing.
#pragma once
#include <cmath>
#include <vector>

namespace mesh {
struct P2 { double x = 0, z = 0; };

// c: first layer, outflow end of the upper wake -> nose -> outflow end of the lower wake. ds: step per layer.
// Returns layers 0..ds.size(). Both ends keep their x.
inline std::vector<std::vector<P2>> march(const std::vector<P2>& c, const std::vector<double>& ds, double smooth) {
  int n = int(c.size());
  std::vector<std::vector<P2>> L{c};
  using M = double[4];
  struct Row { M a, b, c; double r[2]; };
  std::vector<Row> R(n);
  std::vector<double> V(n), W(n);
  for (size_t l = 0; l < ds.size(); ++l) {
    const auto& q = L.back();
    auto len = [&](int i) { int a = std::max(i - 1, 0), b = std::min(i + 1, n - 1);
      return std::hypot(q[b].x - q[a].x, q[b].z - q[a].z) / (b - a); };
    for (int i = 0; i < n; ++i) V[i] = len(i);
    // Smooth the area where the step is large compared with the spacing along i.
    for (int it = 0; it < 4; ++it) {
      W = V;
      for (int i = 1; i < n - 1; ++i) { double w = 0.25 * std::min(1.0, ds[l] / len(i)); V[i] = (1 - 2 * w) * W[i] + w * (W[i - 1] + W[i + 1]); }
    }
    for (int i = 1; i < n - 1; ++i) {
      double az = (q[i + 1].z - q[i - 1].z) / 2, ax = (q[i + 1].x - q[i - 1].x) / 2;  // (z, x) ordering is right-handed here
      double g2 = az * az + ax * ax, v = V[i] * ds[l];
      double ez = -v * ax / g2, ex = v * az / g2;                                       // step normal to the layer
      // C = B^-1 A
      double C[4] = {(az * ez - ax * ex) / g2, (az * ex + ax * ez) / g2, (ax * ez + az * ex) / g2, (ax * ex - az * ez) / g2};
      double N = std::hypot(ez, ex) / std::sqrt(g2);
      double ee = smooth * N, ei = 2.5 * ee;
      Row& r = R[i];
      for (int m = 0; m < 4; ++m) {
        double d = (m == 0 || m == 3);
        r.a[m] = -0.5 * C[m] - ei * d; r.b[m] = (1 + 2 * ei) * d; r.c[m] = 0.5 * C[m] - ei * d;
      }
      r.r[0] = ez + ee * (q[i + 1].z - 2 * q[i].z + q[i - 1].z);
      r.r[1] = ex + ee * (q[i + 1].x - 2 * q[i].x + q[i - 1].x);
    }
    // Ends: x fixed, z moves with the neighbour.
    auto end = [&](Row& r, bool first) {
      for (int m = 0; m < 4; ++m) { r.a[m] = r.c[m] = 0; r.b[m] = (m == 0 || m == 3); }
      (first ? r.c : r.a)[0] = -1; r.r[0] = r.r[1] = 0;
    };
    end(R[0], true); end(R[n - 1], false);
    // Block Thomas
    auto inv = [](const M& m, M& o) { double d = 1 / (m[0] * m[3] - m[1] * m[2]); o[0] = m[3] * d; o[1] = -m[1] * d; o[2] = -m[2] * d; o[3] = m[0] * d; };
    for (int i = 0; i < n; ++i) {
      Row& r = R[i];
      if (i) {
        Row& p = R[i - 1];
        double b[4] = {r.b[0] - r.a[0] * p.c[0] - r.a[1] * p.c[2], r.b[1] - r.a[0] * p.c[1] - r.a[1] * p.c[3],
                       r.b[2] - r.a[2] * p.c[0] - r.a[3] * p.c[2], r.b[3] - r.a[2] * p.c[1] - r.a[3] * p.c[3]};
        double s0 = r.r[0] - r.a[0] * p.r[0] - r.a[1] * p.r[1], s1 = r.r[1] - r.a[2] * p.r[0] - r.a[3] * p.r[1];
        for (int m = 0; m < 4; ++m) r.b[m] = b[m];
        r.r[0] = s0; r.r[1] = s1;
      }
      M o; inv(r.b, o);
      double c0[4] = {o[0] * r.c[0] + o[1] * r.c[2], o[0] * r.c[1] + o[1] * r.c[3], o[2] * r.c[0] + o[3] * r.c[2], o[2] * r.c[1] + o[3] * r.c[3]};
      double s0 = o[0] * r.r[0] + o[1] * r.r[1], s1 = o[2] * r.r[0] + o[3] * r.r[1];
      for (int m = 0; m < 4; ++m) r.c[m] = c0[m];
      r.r[0] = s0; r.r[1] = s1;
    }
    std::vector<P2> nx(n);
    for (int i = n - 1; i >= 0; --i) {
      Row& r = R[i];
      if (i < n - 1) { Row& p = R[i + 1]; double s0 = p.r[0], s1 = p.r[1]; r.r[0] -= r.c[0] * s0 + r.c[1] * s1; r.r[1] -= r.c[2] * s0 + r.c[3] * s1; }
      nx[i] = {q[i].x + r.r[1], q[i].z + r.r[0]};
    }
    L.push_back(std::move(nx));
  }
  return L;
}
}  // namespace mesh
