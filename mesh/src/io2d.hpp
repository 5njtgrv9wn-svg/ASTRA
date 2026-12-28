// Reads and writes one grid folder (PLAN.md 5.4) for the tools that change an existing 2-D mesh.
#pragma once
#include <array>
#include <iterator>
#include <sstream>
#include "grid.hpp"

namespace mesh {
inline std::string read_text(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open " + path);
  return {std::istreambuf_iterator<char>(f), {}};
}

// Value of a "key": "text" or "key": number entry in the flat gen.json; empty when absent.
inline std::string json_value(const std::string& t, const std::string& key) {
  size_t a = t.find('"' + key + '"');
  if (a == std::string::npos) return "";
  a = t.find_first_not_of(" \t\r\n:", a + key.size() + 2);
  if (a == std::string::npos) return "";
  if (t[a] == '"') return t.substr(a + 1, t.find('"', a + 1) - a - 1);
  return t.substr(a, t.find_first_of(",}\n", a) - a);
}

inline Grid read_folder(const std::string& dir) {
  Grid g;
  std::string raw = read_text(dir + "/grid.x");
  size_t at = 0;
  auto take = [&](void* d, size_t n) {
    if (at + n > raw.size()) throw std::runtime_error(dir + "/grid.x is too short");
    std::copy_n(raw.data() + at, n, static_cast<char*>(d)); at += n;
  };
  int32_t nb; take(&nb, 4);
  if (nb < 1 || nb > 100000) throw std::runtime_error(dir + "/grid.x: bad block count");
  std::vector<std::array<int32_t, 3>> dims(nb);
  size_t want = 4 + 12 * size_t(nb);
  for (auto& d : dims) { take(d.data(), 12); if (d[0] < 2 || d[1] < 2 || d[2] < 2) throw std::runtime_error("bad block size"); want += 24 * size_t(d[0]) * d[1] * d[2]; }
  if (want != raw.size()) throw std::runtime_error(dir + "/grid.x: size does not fit its header");
  for (auto& d : dims) {
    Block b(d[0], d[1], d[2]);
    for (double Vec3::*c : {&Vec3::x, &Vec3::y, &Vec3::z}) for (auto& v : b.p) take(&(v.*c), 8);
    g.blocks.push_back(std::move(b));
  }

  std::string gen = read_text(dir + "/gen.json");
  g.case_name = json_value(gen, "case"); g.level = json_value(gen, "level");
  g.first_cell = std::stod(json_value(gen, "first_cell_target"));
  std::vector<std::string> names;
  size_t a = gen.find("\"wall_names\""), e = gen.find(']', a);
  if (a == std::string::npos) throw std::runtime_error(dir + "/gen.json: no wall_names");
  a = gen.find('[', a);
  while ((a = gen.find('"', a)) < e) { size_t b = gen.find('"', a + 1); names.push_back(gen.substr(a + 1, b - a - 1)); a = b + 1; }

  std::istringstream f(read_text(dir + "/grid.nmf"));
  std::string line; size_t n = 0, wall = 0;
  while (std::getline(f, line)) {
    std::istringstream s(line.substr(0, line.find('#')));
    std::string t;
    if (!(s >> t) || n++ < size_t(nb) + 1) continue;  // comments, block count and block sizes
    Patch p; p.type = t;
    auto side = [&](Side& q) { if (!(s >> q.block >> q.face >> q.s1 >> q.e1 >> q.s2 >> q.e2)) throw std::runtime_error("bad line in grid.nmf: " + line); };
    side(p.a);
    if (t == "ONE_TO_ONE") { side(p.b); s >> t; p.swap = t == "TRUE"; }
    if (p.type == "WALL") { if (wall >= names.size()) throw std::runtime_error("gen.json has too few wall_names"); p.wall_name = names[wall++]; }
    g.patches.push_back(p);
  }
  return g;
}

// Writes the three generator files into exactly `dir`; grid.json comes from bin/check.
inline void write_folder(const Grid& g, const std::string& dir) {
  std::filesystem::create_directories(dir);
  std::filesystem::remove(dir + "/grid.json");
  write_plot3d(g, dir + "/grid.x");
  write_nmf(g, dir + "/grid.nmf");
  std::ofstream f(dir + "/gen.json");
  f.precision(17);
  f << "{\"case\": \"" << g.case_name << "\", \"level\": \"" << g.level << "\", \"first_cell_target\": " << g.first_cell << ", \"wall_names\": [";
  const char* sep = "";
  for (auto& p : g.patches) if (p.type == "WALL") { f << sep << '"' << p.wall_name << '"'; sep = ", "; }
  f << "]}\n";
  f.close();
  if (!f) throw std::runtime_error("write failed: " + dir + "/gen.json");
}

inline void refuse_same_folder(const std::string& in, const std::string& out) {
  std::error_code e;
  if (std::filesystem::equivalent(in, out, e)) throw std::runtime_error("output folder must differ from the input folder");
}

// A single-block C-mesh as gen2d writes it: returns the number of cells on each side of the wake cut.
inline int cmesh_wake_cells(const Grid& g) {
  const Patch *wall = nullptr, *cut = nullptr;
  for (auto& p : g.patches) { if (p.type == "WALL") wall = wall ? nullptr : &p; if (p.type == "ONE_TO_ONE") cut = cut ? nullptr : &p; }
  if (g.blocks.size() != 1 || g.blocks[0].nk != 2 || !wall || !cut) throw std::runtime_error("not a single-block 2-D C-mesh");
  int ni = g.blocks[0].ni, w = cut->a.e2 - 1;
  if (wall->a.face != JMIN || cut->a.face != JMIN || cut->b.face != JMIN || cut->a.s2 != 1 || cut->b.s2 != ni || cut->b.e2 != ni - w ||
      wall->a.s2 != w + 1 || wall->a.e2 != ni - w)
    throw std::runtime_error("not a C-mesh with the wake cut and wall on jmin");
  return w;
}
}  // namespace mesh
