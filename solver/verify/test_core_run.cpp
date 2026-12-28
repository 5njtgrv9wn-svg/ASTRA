// The program itself, on NASA's flat plate with 34x24 cells: uncut in double and single, cut into 4 re-indexed
// blocks, restart, honest status. Arguments: work folder. Run from solver/.
#include <cmath>
#include <cstdlib>
#include <cstring>
#include "../core/json.h"
#include "core_grids.h"

static std::string W;
static int sh(const std::string& c) { int r = system(c.c_str()); return WIFEXITED(r) ? WEXITSTATUS(r) : -1; }
static int cfd(const std::string& grid, const std::string& out, const std::string& more) {
  return sh("bin/cfd --case ../cases/flat_plate.json --grid " + W + "/" + grid + " --out " + W + "/" + out + " " + more + " > " + W + "/" + out + ".log 2>&1");
}
static double cd(const std::string& run) { return read_json(W + "/" + run + "/forces.json").at("total").number("cd"); }
static std::string status(const std::string& run) { return read_json(W + "/" + run + "/status.json").text("status"); }

int main(int argc, char** argv) {
  W = argc > 1 ? argv[1] : "build/run_test";
  if (sh("mkdir -p " + W + " && python3 tools/testgrids.py plate --out " + W + "/plate --cells 34 > /dev/null && python3 tools/testgrids.py split --grid " + W +
         "/plate --out " + W + "/cut --blocks 4 --random 3 > /dev/null")) { printf("test meshes could not be made\n"); return 1; }
  try {
    CHECK(cfd("plate", "double", "--precision double --orders 8") == 0, "double run did not converge");
    CHECK(cfd("plate", "single", "--precision single") == 0, "single run did not converge");
    CHECK(cfd("cut", "cut_double", "--precision double --orders 8") == 0, "cut run did not converge");
    double a = cd("double"), b = cd("single"), c = cd("cut_double");
    CHECK(std::fabs(a - b) < 0.5e-4, "single and double CD differ: %.7f %.7f", b, a);
    CHECK(std::fabs(a - c) < 1e-8, "cut and uncut CD differ: %.10f %.10f", c, a);
    printf("  CD double %.8f, single - double %.1e, cut - uncut %.1e\n", a, b - a, c - a);
    CHECK(cfd("plate", "short", "--max-iter 30") == 3 && status("short") == "stalled", "30 iterations not reported as stalled");
    CHECK(cfd("plate", "again", "--restart " + W + "/double --precision double --max-iter 5") == 3, "restart failed");
    CHECK(std::fabs(cd("again") - a) < 1e-7, "restart moved CD from %.9f to %.9f", a, cd("again"));
    CHECK(cfd("nothing", "bad", "") == 1, "missing mesh not reported");
    CHECK(sh("bin/cfd --case x --grid y --out z --device gpu --precision half > /dev/null 2>&1") == 2, "bad option not reported");
  } catch (std::exception& e) { CHECK(false, "%s", e.what()); }
  return finish("test_core_run");
}
