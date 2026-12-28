// Closed cells, volumes, joins in all 24 orientations, a block joined to itself, wall distance.
#include <cmath>
#include "core_grids.h"

int main() {
  const int ni = 7, cut = 3, nj = 4, nk = 5;
  Sides t{BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_WALL, BC_FARFIELD};
  Grid u = one_block(ni, nj, nk, wavy, t); Metrics mu = compute_metrics(u); compute_wall_distance(u, mu);
  double V = 0, open = 0; const Block& U = u.blocks[0];
  for (int k = 0; k < nk; k++) for (int j = 0; j < nj; j++) for (int i = 0; i < ni; i++) {
    size_t c = size_t(U.cell(i, j, k)); V += mu.vol[c];
    for (int x = 0; x < 3; x++) { double s = 0; for (int d = 0; d < 3; d++) s += mu.s[d][x][c + size_t(U.stride(d))] - mu.s[d][x][c]; open = std::max(open, std::fabs(s)); }
  }
  CHECK(open < 1e-16, "cells not closed: %.2e", open);
  CHECK(std::fabs(V - 1) < 1e-14, "volumes sum to %.16f, not 1", V);
  double worst = 0;
  for (int k = 0; k < nk; k++) for (int j = 0; j < nj; j++) for (int i = 0; i < ni; i++) { size_t c = size_t(U.cell(i, j, k)); worst = std::max(worst, std::fabs(mu.dist[c] - mu.c[2][c])); }
  CHECK(worst < 1e-15, "distance to a flat wall is wrong by %.2e", worst);

  for (Orient o : rotations()) {
    Grid g = two_blocks(ni, cut, nj, nk, wavy, t, o); Metrics m = compute_metrics(g); compute_wall_distance(g, m);
    double dc = 0, dv = 0, dd = 0; size_t bad = 0;
    for (int k = 0; k < nk; k++) for (int j = 0; j < nj; j++) for (int i = 0; i < ni; i++) {
      size_t a = size_t(U.cell(i, j, k)), b = size_t(cut_cell(g, cut, o, ni, i, j, k, nj, nk));
      for (int x = 0; x < 3; x++) dc = std::max(dc, std::fabs(mu.c[x][a] - m.c[x][b]));
      dv = std::max(dv, std::fabs(mu.vol[a] - m.vol[b]) / mu.vol[a]); dd = std::max(dd, std::fabs(mu.dist[a] - m.dist[b]));
    }
    CHECK(dc < 1e-15 && dv < 1e-11 && dd < 1e-15, "re-indexed block: centre %.1e volume %.1e distance %.1e", dc, dv, dd);
    // Ghosts of block 1 beyond the join are cells cut, cut+1 of the uncut block; and back.
    std::vector<int> val(size_t(g.total), -1), id(size_t(g.total), -1);
    for (int k = 0; k < nk; k++) for (int j = 0; j < nj; j++) for (int i = 0; i < ni; i++) val[size_t(cut_cell(g, cut, o, ni, i, j, k, nj, nk))] = U.cell(i, j, k);
    for (size_t q = 0; q < g.ghost_dst.size(); q++) val[size_t(g.ghost_dst[q])] = val[size_t(g.ghost_src[q])];
    const Block &A = g.blocks[0], &B = g.blocks[1];
    int d = 0; while (o.perm[d] != 0) d++;
    int s = o.flip[d] ? -B.stride(d) : B.stride(d);
    for (int k = 0; k < nk; k++) for (int j = 0; j < nj; j++) for (int l = 0; l < 2; l++) {
      bad += val[size_t(A.cell(cut + l, j, k))] != U.cell(cut + l, j, k);
      bad += val[size_t(cut_cell(g, cut, o, ni, cut, j, k, nj, nk) - (l + 1) * s)] != U.cell(cut - 1 - l, j, k);
    }
    CHECK(bad == 0, "%zu wrong ghost cells", bad);
  }

  // C-mesh: rays from a slit; jmin is wake, wall, wake, and the two wake parts are joined to each other.
  {
    const int n = 12, w = 3, h = 5; Grid g; Block B; B.ni = n; B.nj = h; B.nk = 1; B.offset = 0;
    for (int k = 0; k <= 1; k++) for (int j = 0; j <= h; j++) for (int i = 0; i <= n; i++) {
      double x, z, r = 0.2 * j; int m = i < n - i ? i : n - i; double sg = i <= n / 2 ? 1 : -1;
      x = 1 + double(w - m) / w; z = 0;                       // wake for m <= w
      if (m > w) { double a = M_PI * (m - w) / (n / 2 - w); x = 0.5 * (1 + std::cos(a)); z = 0.1 * std::sin(a); if (m == n / 2) z = 0; }
      double nx = m > w ? -std::sin(0.5 * M_PI * (m - w) / (n / 2 - w)) : 0, nz = std::sqrt(1 - nx * nx); if (m == n / 2) nz = 0;
      B.x.push_back(x + r * nx); B.y.push_back(1.0 - k); B.z.push_back(j ? sg * (z + r * nz) : (z == 0 ? 0 : sg * z));
    }
    for (auto& y : B.y) y = 1 - y;                            // i runs upper wake -> nose -> lower wake, so k must run toward +y
    g.blocks.push_back(B);
    auto P = [&](int type, int f, int a, int b, int c, int d) { Patch p; p.type = type; p.block = 0; p.face = f; p.r[0] = a; p.r[1] = b; p.r[2] = c; p.r[3] = d; p.line = 0; p.name = bc_name(type); g.patches.push_back(p); };
    P(BC_WALL, 5, 1, 2, w + 1, n - w + 1); P(BC_FARFIELD, 6, 1, 2, 1, n + 1); P(BC_FARFIELD, 3, 1, h + 1, 1, 2); P(BC_FARFIELD, 4, 1, h + 1, 1, 2);
    P(BC_SYMMETRY, 1, 1, n + 1, 1, h + 1); P(BC_SYMMETRY, 2, 1, n + 1, 1, h + 1);
    g.wall_names.push_back("slit");
    g.joins.push_back(Join{{0, 0}, {5, 5}, {{1, 2, 1, w + 1}, {1, 2, n + 1, n - w + 1}}, false, 0});
    try {
      check_and_link(g); Metrics m = compute_metrics(g);
      CHECK(g.two_d, "C-mesh not seen as 2-D"); CHECK(g.ghost_dst.size() == size_t(4 * w), "self-join has %zu ghosts", g.ghost_dst.size());
      const Block& C = g.blocks[0]; int bad = 0; double miss = 0;
      std::vector<int> val(size_t(g.total), -1);
      for (int j = 0; j < h; j++) for (int i = 0; i < n; i++) val[size_t(C.cell(i, j, 0))] = i + 100 * j;
      for (size_t q = 0; q < g.ghost_dst.size(); q++) val[size_t(g.ghost_dst[q])] = val[size_t(g.ghost_src[q])];
      for (int i = 0; i < w; i++) for (int l = 0; l < 2; l++) { bad += val[size_t(C.cell(i, -1 - l, 0))] != n - 1 - i + 100 * l; bad += val[size_t(C.cell(n - 1 - i, -1 - l, 0))] != i + 100 * l; }
      for (int i = 0; i < w; i++) { size_t a = size_t(C.cell(i, 0, 0)), b = size_t(C.cell(n - 1 - i, 0, 0)); for (int x = 0; x < 3; x++) miss = std::max(miss, std::fabs(m.s[1][x][a] + m.s[1][x][b])); }
      CHECK(bad == 0, "%d wrong ghosts across the wake", bad); CHECK(miss < 1e-15, "wake faces not opposite: %.1e", miss);
    } catch (std::exception& e) { CHECK(false, "C-mesh rejected: %s", e.what()); }
  }

  // Curved wall (part of a sphere, coarse facets): tree search against a search over dense samples of the facets.
  {
    Map f = [](double a, double b, double c) { double r = 1 + c * c * 2, p = 0.8 * (a - 0.5), q = 0.8 * (b - 0.5); return P3{r * std::sin(p), r * std::cos(p) * std::sin(q), r * std::cos(p) * std::cos(q)}; };
    Grid g = one_block(6, 5, 6, f, t); Metrics m = compute_metrics(g); compute_wall_distance(g, m);
    const Block& B = g.blocks[0]; double err = 0;
    for (int k = 0; k < 6; k++) for (int j = 0; j < 5; j++) for (int i = 0; i < 6; i++) {
      size_t c = size_t(B.cell(i, j, k)); double best = 1e9;
      for (int q = 0; q < 5; q++) for (int p = 0; p < 6; p++) {
        P3 v[4]; for (int e = 0; e < 4; e++) { size_t n = size_t(B.pt(p + (e == 1 || e == 2), q + (e >= 2), 0)); v[e] = {B.x[n], B.y[n], B.z[n]}; }
        P3 o; for (size_t x = 0; x < 3; x++) o[x] = 0.25 * (v[0][x] + v[1][x] + v[2][x] + v[3][x]);
        for (int e = 0; e < 4; e++) for (int r = 0; r <= 60; r++) for (int s = 0; r + s <= 60; s++) {
          double d2 = 0; for (size_t x = 0; x < 3; x++) { double y = o[x] + (v[e][x] - o[x]) * r / 60 + (v[(e + 1) % 4][x] - o[x]) * s / 60 - m.c[x][c]; d2 += y * y; }
          best = std::min(best, d2);
        }
      }
      best = std::sqrt(best); err = std::max(err, m.dist[c] - best);
      CHECK(m.dist[c] <= best + 1e-14 && best - m.dist[c] < 2e-3, "wall distance %.6f, samples give %.6f", m.dist[c], best);
    }
  }
  return finish("test_core_geometry");
}
