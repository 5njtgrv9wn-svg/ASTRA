// Writes synthetic grids with known properties: make_grids <root> [big]
// Good grids; test_check.py damages copies of them.
#include <cmath>
#include <cstdio>

#include "../src/grid.hpp"
using namespace mesh;

static const int kAxis[7] = {-1, 2, 2, 0, 0, 1, 1}, kPrim[7] = {-1, 0, 0, 1, 1, 2, 2}, kSec[7] = {-1, 1, 1, 2, 2, 0, 0};

static Patch face(std::string type, const Block& b, int block, int f, std::string wall = "") {
  int n[3] = {b.ni, b.nj, b.nk};
  Patch p; p.type = type; p.a = {block, f, 1, n[kPrim[f]], 1, n[kSec[f]]}; p.wall_name = wall;
  return p;
}
static std::vector<double> stretched(double h, double r, int n) {
  std::vector<double> s(n + 1, 0.0);
  for (int m = 1; m <= n; ++m, h *= r) s[m] = s[m - 1] + h;
  return s;
}
// i along x, j along y, k along z; wall at kmin, symmetry plane at jmin. angle: between the lines k and i.
static Grid box(std::string name, int ni, int nj, const std::vector<double>& z, double angle) {
  Grid g; g.case_name = name; g.level = "coarse"; g.first_cell = z[1];
  Block b(ni + 1, nj + 1, int(z.size()));
  double c = angle == 90 ? 0 : 1 / std::tan(angle * M_PI / 180);
  for (int k = 0; k < b.nk; ++k) for (int j = 0; j <= nj; ++j) for (int i = 0; i <= ni; ++i)
    b.at(i, j, k) = {double(i) / ni + c * z[k], double(j) / nj, z[k]};
  g.patches = {face("WALL", b, 1, KMIN, "wing"), face("FARFIELD", b, 1, KMAX), face("INFLOW_TOTAL", b, 1, IMIN),
               face("OUTFLOW_PRESSURE", b, 1, IMAX), face("Symmetry-Y", b, 1, JMIN), face("SLIP_WALL", b, 1, JMAX)};
  g.blocks = {b};
  return g;
}

// A right-handed way of laying i, j, k along +-x, +-y, +-z.
struct Turn { int axis[3]; bool back[3]; };
static std::vector<Turn> turns() {
  std::vector<Turn> t;
  int p[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}};
  for (int m = 0; m < 6; ++m) for (int s = 0; s < 8; ++s) {
    int bits = (s & 1) + ((s >> 1) & 1) + (s >> 2);
    if ((bits + (m >= 3)) % 2 == 0) t.push_back({{p[m][0], p[m][1], p[m][2]}, {bool(s & 1), bool(s & 2), bool(s & 4)}});
  }
  return t;  // 24
}
static Block turned(const Turn& t, const int cells[3], double x0) {
  int n[3]; for (int d = 0; d < 3; ++d) n[d] = cells[t.axis[d]] + 1;
  Block b(n[0], n[1], n[2]);
  for (int k = 0; k < n[2]; ++k) for (int j = 0; j < n[1]; ++j) for (int i = 0; i < n[0]; ++i) {
    int q[3] = {i, j, k}, c[3];
    for (int d = 0; d < 3; ++d) c[t.axis[d]] = t.back[d] ? n[d] - 1 - q[d] : q[d];
    b.at(i, j, k) = {x0 + 0.1 * c[0], 0.1 * c[1] + 0.01 * c[1] * c[1], 0.1 * c[2]};
  }
  return b;
}
static int face_at(const Turn& t, int axis, bool high) {  // the face lying at the low or high end of a space axis
  for (int d = 0; d < 3; ++d) if (t.axis[d] == axis) {
    int base[3] = {IMIN, JMIN, KMIN};
    return base[d] + (t.back[d] != high);
  }
  return 0;
}
// fold: the second block lies on the same side of the joint as the first one, a fault only the joint shows.
static Grid joined(int a, int b, bool fold = false) {
  auto all = turns();
  Turn t[2] = {all[a], all[b]};
  Grid g; g.case_name = "joined_" + std::to_string(a) + "_" + std::to_string(b); g.level = "coarse";
  if (fold) g.case_name = "folded";
  int c0[3] = {3, 4, 5}, c1[3] = {2, 4, 5};
  g.blocks = {turned(t[0], c0, 0), turned(t[1], c1, fold ? 0.1 : 0.1 * 3)};
  int fa = face_at(t[0], 0, true), fb = face_at(t[1], 0, fold);
  for (int n = 0; n < 2; ++n)
    for (int f = 1; f <= 6; ++f)
      if (f != (n ? fb : fa)) g.patches.push_back(face(t[n].axis[kAxis[f]] == 1 ? "Symmetry-Y" : "FARFIELD", g.blocks[n], n + 1, f));
  Patch p = face("ONE_TO_ONE", g.blocks[0], 1, fa);
  p.b = face("", g.blocks[1], 2, fb).a;
  p.swap = t[0].axis[kPrim[fa]] != t[1].axis[kPrim[fb]];
  auto flip = [&](int da, int db, int& s, int& e) { if (t[0].back[da] != t[1].back[db]) std::swap(s, e); };
  flip(p.swap ? kSec[fa] : kPrim[fa], kPrim[fb], p.b.s1, p.b.e1);
  flip(p.swap ? kPrim[fa] : kSec[fa], kSec[fb], p.b.s2, p.b.e2);
  g.patches.push_back(p);
  return g;
}

// 2-D C-mesh around a lens with a round nose, in the order of mesh/README.md; the wake cut joins the block to itself.
static Grid cmesh() {
  const int wake = 16, half = 32, nj = 24, ni = 2 * (wake + half) + 1;
  Grid g; g.case_name = "cmesh"; g.level = "coarse"; g.first_cell = 1e-3;
  Block b(ni, nj + 1, 2);
  auto s = stretched(1e-3, 1.15, nj);
  std::vector<Vec3> w(ni), o(ni);
  for (int m = 0; m <= wake + half; ++m) {
    double z = 0, x;
    if (m <= wake) { double t = double(wake - m) / wake; x = 1 + 0.05 * t * wake * (1 + t); }
    else { double t = 0.5 * M_PI * (m - wake) / half; x = 1 - std::sin(t); z = 0.3 * std::sqrt(x) * (1 - x); }
    if (m == wake + half) x = z = 0;
    w[m] = {x, 0, z}; w[ni - 1 - m] = {x, 0, -z + 0.0};
  }
  for (int i = 0; i < ni; ++i) {  // outer curve: straight sides and a half circle, met along rounded directions
    int m = std::min(i, ni - 1 - i);
    double sg = i <= ni / 2 ? 1 : -1, t = std::max(0.0, double(m - wake) / half), a = 0.5 * M_PI * t * t;
    o[i] = {w[i].x - std::sin(a), 0, w[i].z + sg * std::cos(a)};
    if (m == wake + half) o[i].z = 0;
  }
  for (int k = 0; k < 2; ++k) for (int j = 0; j <= nj; ++j) for (int i = 0; i < ni; ++i)
    b.at(i, j, k) = {w[i].x + s[j] * (o[i].x - w[i].x), double(k), w[i].z + s[j] * (o[i].z - w[i].z)};
  Patch cut, wall;
  cut.type = "ONE_TO_ONE"; cut.a = {1, JMIN, 1, 2, 1, wake + 1}; cut.b = {1, JMIN, 1, 2, ni, ni - wake};
  wall.type = "WALL"; wall.wall_name = "airfoil"; wall.a = {1, JMIN, 1, 2, wake + 1, ni - wake};
  g.patches = {cut, wall, face("FARFIELD", b, 1, JMAX), face("FARFIELD", b, 1, IMIN), face("FARFIELD", b, 1, IMAX),
               face("Symmetry-Y", b, 1, KMIN), face("Symmetry-Y", b, 1, KMAX)};
  g.blocks = {b};
  return g;
}

// Thin cells on a strongly curved, warped (saddle) wall: height 1e-5 against a sagitta near 1e-3.
static Grid warped() {
  auto z = stretched(1e-5, 1.15, 30);
  Grid g = box("warped", 12, 12, z, 90);
  for (auto& p : g.blocks[0].p) {
    double x = p.x, y = p.y, h = p.z, a = 0.8 * y * y, zx = a, zy = 1.6 * x * y, l = std::sqrt(1 + zx * zx + zy * zy);
    p = {x - h * zx / l, y - h * zy / l, x * a + h / l};
  }
  return g;
}
// A wedge whose inner edge is collapsed onto the y axis.
static Grid pole() {
  Grid g; g.case_name = "pole"; g.level = "coarse";
  Block b(5, 4, 7);  // i radius, j along y, k angle; x = r cos, z = r sin
  for (int k = 0; k < 7; ++k) for (int j = 0; j < 4; ++j) for (int i = 0; i < 5; ++i) {
    double a = 0.25 * k; b.at(i, j, k) = {i * std::cos(a) + 0.0, double(j), i * std::sin(a) + 0.0};
  }
  g.patches = {face("POLE_DIR1", b, 1, IMIN), face("FARFIELD", b, 1, IMAX), face("Symmetry-Y", b, 1, JMIN),
               face("FARFIELD", b, 1, JMAX), face("FARFIELD", b, 1, KMIN), face("FARFIELD", b, 1, KMAX)};
  g.blocks = {b};
  return g;
}

int main(int argc, char** argv) {
  if (argc < 2) return 2;
  std::string root = argv[1];
  if (argc > 2) {  // big grids: 4.85 M and 5.02 M cells
    write_grid(box("big", 200, 97, stretched(1e-6, 1.05, 250), 90), root);
    write_grid(box("toobig", 200, 100, stretched(1e-6, 1.05, 251), 90), root);
    return 0;
  }
  std::vector<double> even(7); for (int m = 0; m < 7; ++m) even[m] = 0.25 * m;
  write_grid(box("uniform", 8, 5, even, 90), root);
  write_grid(box("stretched", 10, 6, stretched(1e-5, 1.15, 42), 60), root);
  write_grid(box("growth", 10, 6, stretched(1e-5, 1.3, 42), 90), root);
  write_grid(box("sheared", 10, 6, stretched(1e-5, 1.1, 42), 15), root);
  for (int m = 0; m < 24; ++m) { write_grid(joined(0, m), root); write_grid(joined(m, (7 * m + 5) % 24), root); }
  Grid f = joined(0, 0, true);
  for (int k = 0; k < f.blocks[1].nk; ++k) for (int j = 0; j < f.blocks[1].nj; ++j)  // remove round-off at the joint
    f.blocks[1].at(2, j, k).x = f.blocks[0].at(3, j, k).x;
  write_grid(f, root);
  write_grid(cmesh(), root);
  write_grid(warped(), root);
  write_grid(pole(), root);
}
