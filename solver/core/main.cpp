// solver/bin/cfd: see docs/OUTPUT.md for the command line and the files it writes.
#include <sys/stat.h>
#include "run.h"
#include "../metal/device.h"

static const char* usage =
  "cfd --case X.json --grid DIR --out DIR [--device cpu|gpu] [--precision single|double]\n"
  "    [--max-iter N] [--cfl C] [--sweeps N] [--orders N] [--restart DIR] [--sst-a1 A]\n"
  "    [--turbulence SSTm|SST-Vm|SA] [--qcr on|off] [--flux roe|hllc|ausm] [--limiter none|van_albada|minmod|koren|weno3]\n"
  "cfd --check-grid DIR     read and check a mesh, then stop\n"
  "Exit code: 0 converged, 1 bad input, 2 bad command line, 3 stalled, 4 diverged.\n";

static void make_dirs(const std::string& p) {
  for (size_t i = 1; i <= p.size(); i++) if (i == p.size() || p[i] == '/') mkdir(p.substr(0, i).c_str(), 0755);
  struct stat s; if (stat(p.c_str(), &s) != 0 || !S_ISDIR(s.st_mode)) throw std::runtime_error("cannot create " + p);
}

int main(int argc, char** argv) {
  RunOptions o; std::string check, model, qcr, flux, limiter;       // these four replace what the case file says
  auto bad = [&](const std::string& m) { fprintf(stderr, "cfd: %s\n%s", m.c_str(), usage); return 2; };
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    if (a == "--help" || a == "-h") { printf("%s", usage); return 0; }
    if (i + 1 >= argc) return bad(a + " needs a value or is unknown");
    std::string v = argv[++i]; char* e = nullptr;
    double x = strtod(v.c_str(), &e); bool isnum = !v.empty() && !*e && std::isfinite(x);
    if (a == "--case") o.case_path = v; else if (a == "--grid") o.grid_dir = v; else if (a == "--out") o.out_dir = v;
    else if (a == "--restart") o.restart_dir = v; else if (a == "--device") o.device = v; else if (a == "--precision") o.precision = v;
    else if (a == "--check-grid") check = v;
    else if (a == "--turbulence") model = v; else if (a == "--flux") flux = v; else if (a == "--limiter") limiter = v;
    else if (a == "--qcr") { if (v != "on" && v != "off") return bad("--qcr needs on or off"); qcr = v; }
    else if (a == "--max-iter") { if (!isnum || x < 1 || x > 1e9) return bad("--max-iter needs a positive integer"); o.max_iter = int(x); }
    else if (a == "--sweeps") { if (!isnum || x < 1 || x > 100) return bad("--sweeps needs 1..100"); o.sweeps = int(x); }
    else if (a == "--cfl") { if (!isnum || x <= 0) return bad("--cfl needs a positive number"); o.cfl_max = x; }
    else if (a == "--orders") { if (!isnum || x < 4) return bad("--orders needs a number of at least 4"); o.orders = x; }
    else if (a == "--sst-a1") { if (!isnum || x < 0.25 || x > 0.5) return bad("--sst-a1 needs 0.25..0.5"); o.sst_a1 = x; }
    else return bad("unknown option " + a);
  }
  try {
    if (!check.empty()) {
      Grid g = read_grid(check); compute_metrics(g);
      printf("%s: %zu blocks, %ld cells, %s, %zu joins, all checks passed\n", check.c_str(), g.blocks.size(), g.interior, g.two_d ? "2-D" : "3-D", g.joins.size());
      return 0;
    }
    if (o.case_path.empty() || o.grid_dir.empty() || o.out_dir.empty()) return bad("--case, --grid and --out are required");
    if (o.precision != "single" && o.precision != "double") return bad("--precision must be single or double");
    if (o.device != "cpu" && o.device != "gpu") return bad("--device must be cpu or gpu");
    if (o.device == "gpu" && o.precision != "single") return bad("the GPU has no double precision: use --precision single");
    Case c = read_case(o.case_path);
    if (!model.empty()) set_turbulence(c, model);
    if (!qcr.empty()) c.qcr = qcr == "on";
    if (!flux.empty()) c.flux = pick(FLUXES, flux, "--flux");
    if (!limiter.empty()) c.limiter = pick(LIMITERS, limiter, "--limiter");
    Grid g = read_grid(o.grid_dir);
    Metrics m = compute_metrics(g);
    compute_wall_distance(g, m);
    Setup su = make_setup(c, g); su.a1 = o.sst_a1;
    make_dirs(o.out_dir);
    printf("%s: %ld cells, %zu blocks, %s, Mach %g, Re %g, %s, %s, %s%s, flux %s, limiter %s, far-field vortex %s, SST a1 %g\n", c.name.c_str(), g.interior, g.blocks.size(),
           g.two_d ? "2-D" : "3-D", c.mach, c.reynolds, c.incompressible ? "incompressible" : "compressible", o.precision.c_str(),
           c.turbulence_model.c_str(), c.qcr ? " with QCR" : "", FLUXES[size_t(su.flux)], LIMITERS[size_t(su.limiter)], su.vortex ? "on" : "off", su.a1);
    // On the GPU the mesh points and metrics are not needed any more once the solver has its own copies.
    auto spare = [&] {
      m = Metrics{};
      // Empty initializer lists can leave the vector capacity allocated.
      for (auto& B : g.blocks)
        for (auto* v : {&B.x, &B.y, &B.z}) std::vector<double>().swap(*v);
    };
    return o.precision == "single" ? run_cpu<float>(o, c, g, m, su, o.device == "gpu" ? make_gpu_device : nullptr, spare) : run_cpu<double>(o, c, g, m, su);
  } catch (std::exception& e) { fprintf(stderr, "cfd: error: %s\n", e.what()); return 1; }
}
