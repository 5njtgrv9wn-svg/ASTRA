// Airfoil C-meshes: bin/gen2d <case> <coarse|medium|fine> <grids root>
#include <cstdio>
#include "section2d.hpp"
using namespace mesh;

// Settings per case. Any other name is accepted together with --shape and uses the rae2822 settings.
static CMeshSpec spec_for(const std::string& name) {
  CMeshSpec s;
  if (name == "naca0012") { s.h = 0.7 * 4.5e-6; s.far = 500; }
  else { s.h = 0.7 * 4.1e-6; s.far = 100; s.n_wake = 144; s.n_side = 240; s.fan_d0 = 0.005; }  // shorter wake, more cells on the section
  if (name == "rae2822") s.shock_ds = 0.004;
  return s;
}

static Block every_second(const Block& f) {
  Block b((f.ni - 1) / 2 + 1, (f.nj - 1) / 2 + 1, f.nk);
  for (int k = 0; k < b.nk; ++k) for (int j = 0; j < b.nj; ++j) for (int i = 0; i < b.ni; ++i) b.at(i, j, k) = f.at(2 * i, 2 * j, k);
  return b;
}

int main(int argc, char** argv) try {
  const char* usage =
      "usage: gen2d <case> <coarse|medium|fine> <grids root> [--shape FILE.bsp] [--shock X0 X1 DS | --no-shock]\n"
      "  naca0012 uses the formula; other cases read model/shapes/<case>.bsp or FILE.bsp\n"
      "  --shock: spacing DS (fine level, chords) for X0 < x/c < X1 on the upper surface; rae2822 has 0.45 0.65 0.004\n";
  if (argc < 4) { std::fputs(usage, stderr); return 2; }
  std::string name = argv[1], level = argv[2], file;
  CMeshSpec sp = spec_for(name);
  for (int a = 4; a < argc; ++a) {
    std::string o = argv[a];
    if (o == "--shape" && a + 1 < argc) file = argv[++a];
    else if (o == "--no-shock") sp.shock_ds = 0;
    else if (o == "--shock" && a + 3 < argc) {
      sp.shock_x0 = std::stod(argv[a + 1]); sp.shock_x1 = std::stod(argv[a + 2]); sp.shock_ds = std::stod(argv[a + 3]); a += 3;
      if (!(sp.shock_x0 > 0 && sp.shock_x0 < sp.shock_x1 && sp.shock_x1 < 1 && sp.shock_ds > 0)) throw std::runtime_error("bad --shock values");
    } else { std::fputs(usage, stderr); return 2; }
  }
  Section sec = name == "naca0012" && file.empty() ? naca0012() : bspline_section(file.empty() ? shape_path(name, argv[0]) : file);
  if (sp.shock_ds > 0) sec.symmetric = false;  // only the upper surface is clustered
  CMesh m(sec, sp);
  Grid g; g.case_name = name; g.level = level;
  double step;
  if (level == "fine") { step = 1; g.blocks.push_back(m.generate(1)); }
  else if (level == "medium") { step = 1.5; g.blocks.push_back(m.generate(1.5)); }
  else if (level == "coarse") { step = 2; g.blocks.push_back(every_second(m.generate(1))); }
  else throw std::runtime_error("unknown level " + level);
  g.first_cell = sp.h * step;
  const Block& b = g.blocks[0];
  int ni = b.ni, nj = b.nj, w = int(std::lround(sp.n_wake / step));  // the cut has w cells on each side
  // Primary direction first: k for j faces, i for k faces, j for i faces.
  g.patches = {
      {"WALL", {1, JMIN, 1, 2, w + 1, ni - w}, {}, false, "airfoil"},
      {"ONE_TO_ONE", {1, JMIN, 1, 2, 1, w + 1}, {1, JMIN, 1, 2, ni, ni - w}, false, ""},
      {"FARFIELD", {1, JMAX, 1, 2, 1, ni}, {}, false, ""},
      {"FARFIELD", {1, IMIN, 1, nj, 1, 2}, {}, false, ""},
      {"FARFIELD", {1, IMAX, 1, nj, 1, 2}, {}, false, ""},
      {"Symmetry-Y", {1, KMIN, 1, ni, 1, nj}, {}, false, ""},
      {"Symmetry-Y", {1, KMAX, 1, ni, 1, nj}, {}, false, ""}};
  std::string dir = write_grid(g, argv[3]);
  std::printf("%s: %d x %d x %d cells\n", dir.c_str(), ni - 1, nj - 1, b.nk - 1);
} catch (const std::exception& e) { std::fprintf(stderr, "gen2d: %s\n", e.what()); return 1; }
