// Shared mesh containers and the writer for PLAN.md section 5.4.
// The checker (check.cpp) must NOT include this file: it has its own reader.
#pragma once
#include <bit>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace mesh {
static_assert(std::endian::native == std::endian::little);

struct Vec3 { double x = 0, y = 0, z = 0; };

// ni, nj, nk are POINTS. i runs fastest.
struct Block {
  int ni = 0, nj = 0, nk = 0;
  std::vector<Vec3> p;
  Block() = default;
  Block(int i, int j, int k) : ni(i), nj(j), nk(k), p(size_t(i) * j * k) {}
  size_t id(int i, int j, int k) const { return i + size_t(ni) * (j + size_t(nj) * k); }
  Vec3& at(int i, int j, int k) { return p[id(i, j, k)]; }
  const Vec3& at(int i, int j, int k) const { return p[id(i, j, k)]; }
  int64_t cells() const { return int64_t(ni - 1) * (nj - 1) * (nk - 1); }
};

// Neutral map face numbers; (primary, secondary) directions in brackets.
enum Face { KMIN = 1, KMAX = 2, /*(i,j)*/ IMIN = 3, IMAX = 4, /*(j,k)*/ JMIN = 5, JMAX = 6 /*(k,i)*/ };

// One side of a patch. Block and point indices start at 1, as in the file.
// s1..e1 always runs along this face's own primary direction and s2..e2 along its own
// secondary direction, also when swap is true.
//
// How the two sides of a ONE_TO_ONE pair up (the first point of a range meets the first
// point of the matching range, and so on, one step at a time):
//   swap false: a.s1..e1 meets b.s1..e1, and a.s2..e2 meets b.s2..e2
//   swap true:  a.s1..e1 meets b.s2..e2, and a.s2..e2 meets b.s1..e1
// Directions that run opposite ways are NOT a swap: write one of the two ranges decreasing.
// C-mesh wake cut on jmin (primary k, secondary i), n points from outflow to trailing edge:
//   a = {1, JMIN, 1, 2, 1, n}, b = {1, JMIN, 1, 2, ni, ni - n + 1}, swap false
struct Side { int block = 1, face = JMIN, s1 = 1, e1 = 1, s2 = 1, e2 = 1; };

struct Patch {
  std::string type;      // WALL, FARFIELD, Symmetry-Y, ONE_TO_ONE, POLE_DIR1, POLE_DIR2,
                         // SLIP_WALL, INFLOW_TOTAL, OUTFLOW_PRESSURE
  Side a, b;             // b is used by ONE_TO_ONE only
  bool swap = false;
  std::string wall_name; // WALL only: airfoil, wing, wing_tip, fuselage, tail, tail_tip
};

struct Grid {
  std::string case_name, level;  // level: coarse, medium, fine
  std::vector<Block> blocks;
  std::vector<Patch> patches;
  double first_cell = 0;         // target first-cell height, mesh units
  int64_t cells() const { int64_t n = 0; for (auto& b : blocks) n += b.cells(); return n; }
};

inline void write_plot3d(const Grid& g, const std::string& path) {
  std::ofstream f(path, std::ios::binary);
  auto put = [&](const void* d, size_t n) { f.write(static_cast<const char*>(d), std::streamsize(n)); };
  int32_t nb = int32_t(g.blocks.size());
  put(&nb, 4);
  for (auto& b : g.blocks) { int32_t d[3] = {b.ni, b.nj, b.nk}; put(d, 12); }
  std::vector<double> buf;
  for (auto& b : g.blocks)
    for (double Vec3::*c : {&Vec3::x, &Vec3::y, &Vec3::z}) {
      buf.resize(b.p.size());
      for (size_t n = 0; n < b.p.size(); ++n) buf[n] = b.p[n].*c + 0.0;  // + 0.0 turns -0 into +0, so joins stay bit-identical
      put(buf.data(), buf.size() * 8);
    }
  f.close();
  if (!f) throw std::runtime_error("write failed: " + path);
}

inline void write_nmf(const Grid& g, const std::string& path) {
  std::ofstream f(path);
  f << "# Neutral map file, " << g.case_name << ' ' << g.level << "\n# Block IDIM JDIM KDIM\n"
    << g.blocks.size() << "\n\n";
  for (size_t n = 0; n < g.blocks.size(); ++n)
    f << n + 1 << ' ' << g.blocks[n].ni << ' ' << g.blocks[n].nj << ' ' << g.blocks[n].nk << '\n';
  f << "\n# Type B1 F1 S1 E1 S2 E2 [B2 F2 S1 E1 S2 E2 Swap]\n";
  auto side = [&](const Side& s) {
    f << ' ' << s.block << ' ' << s.face << ' ' << s.s1 << ' ' << s.e1 << ' ' << s.s2 << ' ' << s.e2;
  };
  for (auto& p : g.patches) {
    f << p.type; side(p.a);
    if (p.type == "ONE_TO_ONE") { side(p.b); f << (p.swap ? " TRUE" : " FALSE"); }
    f << '\n';
  }
  f.close();
  if (!f) throw std::runtime_error("write failed: " + path);
}

// Writes grid.x and grid.nmf into <root>/<case>/<level>/ and returns that folder.
// grid.json is written by bin/check, because it holds the measured quality.
// gen.json carries what only the generator knows (first-cell target, wall names).
inline std::string write_grid(const Grid& g, const std::string& root) {
  std::string dir = root + "/" + g.case_name + "/" + g.level;
  std::filesystem::create_directories(dir);
  std::filesystem::remove(dir + "/grid.json");  // results of an older grid
  write_plot3d(g, dir + "/grid.x");
  write_nmf(g, dir + "/grid.nmf");
  std::ofstream f(dir + "/gen.json");
  f.precision(17);
  f << "{\"case\": \"" << g.case_name << "\", \"level\": \"" << g.level
    << "\", \"first_cell_target\": " << g.first_cell << ", \"wall_names\": [";
  bool first = true;
  for (auto& p : g.patches) if (p.type == "WALL") { f << (first ? "" : ", ") << '"' << p.wall_name << '"'; first = false; }
  f << "]}\n";
  f.close();
  if (!f) throw std::runtime_error("write failed: " + dir + "/gen.json");
  return dir;
}
}  // namespace mesh
