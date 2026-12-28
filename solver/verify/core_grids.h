// Small grids built in memory for the core tests: one block cut in two along i, the second part re-indexed.
#pragma once
#include <array>
#include <cstdio>
#include <functional>
#include <string>
#include "../core/mesh.h"

static int checks = 0, failures = 0;
#define CHECK(ok, ...) do { checks++; if (!(ok)) { failures++; printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)
static int finish(const char* name) { printf("%s: %d checks, %d failed\n", name, checks, failures); return failures ? 1 : 0; }

typedef std::array<double, 3> P3;
typedef std::function<P3(double, double, double)> Map;
struct Orient { int perm[3]; bool flip[3]; };     // new direction d runs along old direction perm[d]

[[maybe_unused]] static std::vector<Orient> rotations() {          // the 24 index changes that keep a block right-handed
  std::vector<Orient> r;
  int p[6][3] = {{0,1,2},{1,2,0},{2,0,1},{0,2,1},{2,1,0},{1,0,2}};
  for (int a = 0; a < 6; a++) for (int f = 0; f < 8; f++) {
    int minus = (f & 1) + ((f >> 1) & 1) + (f >> 2);
    if (((a >= 3) + minus) % 2 == 0) r.push_back({{p[a][0], p[a][1], p[a][2]}, {bool(f & 1), bool(f & 2), bool(f & 4)}});
  }
  return r;
}
static Block make_block(int i0, int i1, int nj, int nk, int ni_all, const Map& f, Orient o) {
  int n[3] = {i1 - i0, nj, nk};
  Block B; B.ni = n[o.perm[0]]; B.nj = n[o.perm[1]]; B.nk = n[o.perm[2]]; B.offset = 0;
  for (int k = 0; k <= B.nk; k++) for (int j = 0; j <= B.nj; j++) for (int i = 0; i <= B.ni; i++) {
    int a[3] = {i, j, k}, old[3];
    for (int d = 0; d < 3; d++) old[o.perm[d]] = o.flip[d] ? n[o.perm[d]] - a[d] : a[d];
    P3 p = f(double(old[0] + i0) / ni_all, double(old[1]) / nj, double(old[2]) / nk);
    B.x.push_back(p[0]); B.y.push_back(p[1]); B.z.push_back(p[2]);
  }
  return B;
}
// Map-file face number of an old side (direction, end) after the index change.
static int face_after(Orient o, int dir, int end) {
  int d = 0; while (o.perm[d] != dir) d++;
  static const int first[3] = {3, 5, 1};
  return first[d] + (end ^ int(o.flip[d]));
}
static void full_range(const Block& B, int face, int* r) {
  int n = face <= 2 ? 2 : face <= 4 ? 0 : 1;
  r[0] = 1; r[1] = B.n((n + 1) % 3) + 1; r[2] = 1; r[3] = B.n((n + 2) % 3) + 1;
}
static P3 face_point(const Block& B, int face, int p, int s) {   // p, s from 1
  int n = face <= 2 ? 2 : face <= 4 ? 0 : 1, id[3];
  id[n] = (face - 1) & 1 ? B.n(n) : 0; id[(n + 1) % 3] = p - 1; id[(n + 2) % 3] = s - 1;
  size_t t = size_t(B.pt(id[0], id[1], id[2])); return {B.x[t], B.y[t], B.z[t]};
}
// Finds the ranges and Swap by comparing the corner points.
static Join find_join(const Grid& g, int b1, int f1, int b2, int f2) {
  Join J; J.block[0] = b1; J.block[1] = b2; J.face[0] = f1; J.face[1] = f2; J.line = 0;
  const Block &A = g.blocks[size_t(b1)], &B = g.blocks[size_t(b2)];
  full_range(A, f1, J.r[0]);
  for (int v = 0; v < 8; v++) {
    full_range(B, f2, J.r[1]);
    if (v & 1) std::swap(J.r[1][0], J.r[1][1]);
    if (v & 2) std::swap(J.r[1][2], J.r[1][3]);
    J.swap = v & 4;
    int *a = J.r[0], *b = J.r[1];
    if (face_point(A, f1, a[0], a[2]) != face_point(B, f2, b[0], b[2])) continue;
    P3 u = face_point(A, f1, a[1], a[2]), w = J.swap ? face_point(B, f2, b[0], b[3]) : face_point(B, f2, b[1], b[2]);
    if (u == w) return J;
  }
  printf("find_join: no match\n"); exit(1);
}
typedef std::array<int, 6> Sides;                   // boundary types: imin imax jmin jmax kmin kmax of the uncut block
static void add_side(Grid& g, int b, Orient o, int dir, int end, int type) {
  Patch P; P.type = type; P.block = b; P.face = face_after(o, dir, end); P.line = 0; P.name = bc_name(type);
  full_range(g.blocks[size_t(b)], P.face, P.r);
  g.patches.push_back(P);
  if (type == BC_WALL) g.wall_names.push_back("wall");
}
[[maybe_unused]] static Grid one_block(int ni, int nj, int nk, const Map& f, Sides t) {
  Orient id{{0, 1, 2}, {false, false, false}};
  Grid g; g.blocks.push_back(make_block(0, ni, nj, nk, ni, f, id));
  for (int s = 0; s < 6; s++) add_side(g, 0, id, s / 2, s % 2, t[size_t(s)]);
  check_and_link(g); return g;
}
[[maybe_unused]] static Grid two_blocks(int ni, int cut, int nj, int nk, const Map& f, Sides t, Orient o) {
  Orient id{{0, 1, 2}, {false, false, false}};
  Grid g; g.blocks.push_back(make_block(0, cut, nj, nk, ni, f, id)); g.blocks.push_back(make_block(cut, ni, nj, nk, ni, f, o));
  for (int s = 0; s < 6; s++) {
    if (s != 1) add_side(g, 0, id, s / 2, s % 2, t[size_t(s)]);
    if (s != 0) add_side(g, 1, o, s / 2, s % 2, t[size_t(s)]);
  }
  g.joins.push_back(find_join(g, 0, 4, 1, face_after(o, 0, 0)));
  check_and_link(g); return g;
}
// Cell of the uncut block -> cell of the cut grid.
[[maybe_unused]] static int cut_cell(const Grid& g, int cut, Orient o, int ni, int i, int j, int k, int nj, int nk) {
  if (i < cut) return g.blocks[0].cell(i, j, k);
  int n[3] = {ni - cut, nj, nk}, old[3] = {i - cut, j, k}, a[3];
  for (int d = 0; d < 3; d++) a[d] = o.flip[d] ? n[o.perm[d]] - 1 - old[o.perm[d]] : old[o.perm[d]];
  return g.blocks[1].cell(a[0], a[1], a[2]);
}
// Unit box with bent interior lines and layers squeezed toward z = 0; its six sides stay flat.
[[maybe_unused]] static P3 wavy(double a, double b, double c) {
  double s = 16 * a * (1 - a) * b * (1 - b), z = (std::exp(5 * c) - 1) / (std::exp(5.0) - 1);
  double t = s * 4 * c * (1 - c);
  return {a + 0.05 * t * std::sin(6 * b + 1), b + 0.05 * t * std::cos(5 * a), z * (1 + 0.3 * s * (1 - c) * std::sin(4 * a + 3 * b))};
}
