// The reader accepts good files and names the mistake in broken ones.
#include <cmath>
#include <dirent.h>
#include <fstream>
#include <functional>
#include <sys/stat.h>
#include "../core/case.h"
#include "core_grids.h"

static std::string dir;
static void put(const std::string& n, const std::string& s) { std::ofstream(dir + "/" + n, std::ios::binary) << s; }
static std::string plot3d(const Grid& g) {
  std::string s; int nb = int(g.blocks.size()); s.append((char*)&nb, 4);
  for (auto& B : g.blocks) { int n[3] = {B.ni + 1, B.nj + 1, B.nk + 1}; s.append((char*)n, 12); }
  for (auto& B : g.blocks) for (auto* v : {&B.x, &B.y, &B.z}) s.append((char*)v->data(), v->size() * 8);
  return s;
}
static std::string nmf(const Grid& g) {
  std::string s = "# test\n" + std::to_string(g.blocks.size()) + "\n";
  int b = 1; for (auto& B : g.blocks) s += std::to_string(b++) + " " + std::to_string(B.ni + 1) + " " + std::to_string(B.nj + 1) + " " + std::to_string(B.nk + 1) + "\n";
  auto side = [](int bl, int f, const int* r) { std::string t = " " + std::to_string(bl + 1) + " " + std::to_string(f); for (int i = 0; i < 4; i++) t += " " + std::to_string(r[i]); return t; };
  for (auto& P : g.patches) s += bc_name(P.type) + side(P.block, P.face, P.r) + "\n";
  for (auto& J : g.joins) s += "'ONE_TO_ONE'" + side(J.block[0], J.face[0], J.r[0]) + side(J.block[1], J.face[1], J.r[1]) + (J.swap ? " TRUE\n" : " FALSE\n");
  return s;
}
static void expect(const char* what, const char* words) {
  try { Grid g = read_grid(dir); compute_metrics(g); CHECK(false, "%s was accepted", what); }
  catch (std::exception& e) { CHECK(strstr(e.what(), words), "%s: message was \"%s\", expected \"%s\"", what, e.what(), words); }
}
static std::string swap_text(std::string s, const std::string& a, const std::string& b) {
  size_t p = s.find(a); if (p == std::string::npos) { printf("test error: \"%s\" not found\n", a.c_str()); exit(1); }
  return s.replace(p, a.size(), b);
}
static void bad_json(const char* t) { std::string s = t; bool threw = false; try { JsonParser(s).parse(); } catch (std::exception&) { threw = true; } CHECK(threw, "bad JSON accepted: %s", t); }

int main(int argc, char** argv) {
  dir = argc > 1 ? argv[1] : "build/reader_test"; mkdir(dir.c_str(), 0755);
  Orient o{{1, 2, 0}, {true, true, false}};
  Sides t{BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_FARFIELD, BC_WALL, BC_FARFIELD};
  Grid g = two_blocks(6, 3, 4, 5, wavy, t, o);
  std::string x = plot3d(g), m = nmf(g), j = "{\"wall_names\": [\"a\", \"b\"]}";
  auto reset = [&] { put("grid.x", x); put("grid.nmf", m); put("grid.json", j); };
  reset();
  try { Grid r = read_grid(dir); compute_metrics(r);
        CHECK(r.ghost_dst == g.ghost_dst && r.ghost_src == g.ghost_src, "join lists differ after a round trip through files");
        CHECK(r.patches.size() == g.patches.size() && r.blocks[1].x == g.blocks[1].x, "contents differ"); }
  catch (std::exception& e) { CHECK(false, "good grid rejected: %s", e.what()); }

  put("grid.x", x.substr(0, x.size() - 8)); expect("short grid.x", "bytes"); reset();
  int mark = 4; put("grid.x", std::string((char*)&mark, 4) + x); expect("record markers", "grid.x"); reset();
  { std::string y = x; double v = NAN; memcpy(&y[28 + 80], &v, 8); put("grid.x", y); expect("NaN coordinate", "NaN"); reset(); }
  { Grid b = g; size_t n = size_t(b.blocks[0].pt(3, 2, 2)); b.blocks[0].x[n] = std::nextafter(b.blocks[0].x[n], 9); put("grid.x", plot3d(b)); expect("join off by one bit", "join points differ"); reset(); }
  { Grid b = g; size_t n = size_t(b.blocks[0].pt(1, 2, 2)); b.blocks[0].x[n] += 2; put("grid.x", plot3d(b)); expect("tangled cell", "non-positive volume"); reset(); }
  { Grid b = one_block(4, 4, 4, wavy, t); for (auto& v : b.blocks[0].y) v = -v; put("grid.x", plot3d(b)); put("grid.nmf", nmf(b)); put("grid.json", "{\"wall_names\":[\"a\"]}"); expect("left-handed block", "left-handed"); reset(); }
  { Grid b = one_block(4, 4, 4, wavy, t); for (int q = 0; q <= 4; q++) for (int r = 0; r <= 4; r++) { size_t n = size_t(b.blocks[0].pt(0, q, r)), n0 = size_t(b.blocks[0].pt(0, 0, r)); b.blocks[0].x[n] = b.blocks[0].x[n0]; b.blocks[0].y[n] = b.blocks[0].y[n0]; b.blocks[0].z[n] = b.blocks[0].z[n0]; }
    put("grid.x", plot3d(b)); put("grid.nmf", nmf(b)); put("grid.json", "{\"wall_names\":[\"a\"]}"); expect("collapsed face", "collapsed"); reset(); }
  size_t a = m.find("FARFIELD"), e = m.find('\n', a); std::string line = m.substr(a, e - a + 1);
  put("grid.nmf", swap_text(m, line, "")); expect("uncovered face", "no boundary condition"); reset();
  put("grid.nmf", m + line); expect("face covered twice", "more than once"); reset();
  put("grid.nmf", swap_text(m, "FARFIELD", "FARFEILD")); expect("unknown type", "unknown boundary type"); reset();
  put("grid.nmf", swap_text(m, "FARFIELD", "POLE_DIR1")); expect("pole", "not supported"); reset();
  bool sw = m.find("TRUE") != std::string::npos;
  put("grid.nmf", swap_text(m, sw ? "TRUE" : "FALSE", sw ? "FALSE" : "TRUE")); expect("wrong swap", "differ"); reset();
  put("grid.nmf", swap_text(m, "1 4 5 6", "1 4 5 7")); expect("wrong block size", "differs from grid.x"); reset();
  put("grid.nmf", swap_text(m, "FARFIELD 1 3 1 5", "FARFIELD 1 3 1 9")); expect("range outside", "outside"); reset();
  put("grid.nmf", swap_text(m, "FARFIELD 1 3 1 5", "FARFIELD 1 3 1")); expect("missing number", "integers"); reset();
  put("grid.nmf", swap_text(m, "FARFIELD 1 3", "Symmetry-Y 1 3")); expect("symmetry not in a y plane", "not a plane"); reset();
  put("grid.json", "{\"wall_names\": [\"a\"]}"); expect("too few wall names", "wall_names"); reset();
  put("grid.json", "{\"wall_names\": [\"a\",\"b\",\"c\"]}"); expect("too many wall names", "wall_names"); reset();
  put("grid.json", "{}"); expect("no wall names", "wall_names"); reset();
  remove((dir + "/grid.nmf").c_str()); expect("no map file", "cannot open"); reset();

  for (const char* s : {"", "{", "{\"a\":1,}", "[1 2]", "{\"a\":1}x", "{\"a\":1,\"a\":2}", "nul", "\"abc", "[1e999]"}) bad_json(s);

  // Every case file of the model team.
  int n = 0; DIR* d = opendir("../cases");
  while (dirent* f = d ? readdir(d) : nullptr) {
    std::string name = f->d_name; if (name.size() < 5 || name.substr(name.size() - 5) != ".json") continue;
    n++; try { read_case("../cases/" + name); checks++; } catch (std::exception& er) { CHECK(false, "%s", er.what()); }
  }
  if (d) closedir(d);
  CHECK(n >= 11, "only %d case files found in ../cases", n);
  if (n) {
    std::string good = read_text("../cases/flat_plate.json");
    Case c = read_case("../cases/flat_plate.json"); CHECK(!c.incompressible && c.vorticity_production && !c.has_target_cl, "flat_plate.json misread");
    Case i = read_case("../cases/naca0012_a10.json"); CHECK(i.incompressible && !i.vorticity_production, "naca0012_a10.json misread");
    for (auto r : {std::pair<const char*, const char*>{"\"mach\"", "\"mash\""}, {"SST-Vm", "SA-x"}, {"\"compressible\"", "\"euler\""}, {"\"reynolds\": 5000000.0", "\"reynolds\": \"5e6\""}}) {
      put("case.json", swap_text(good, r.first, r.second)); bool threw = false;
      try { read_case(dir + "/case.json"); } catch (std::exception&) { threw = true; } CHECK(threw, "case with %s accepted", r.second);
    }
  }
  return finish("test_core_reader");
}
