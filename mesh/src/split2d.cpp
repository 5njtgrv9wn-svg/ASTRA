// Cuts a single-block C-mesh into blocks: bin/split2d <grid folder> <output folder> [--i N1,N2,..] [--j M1,..]
// Cut positions are cell counts from the low end. Default: both trailing-edge lines, the leading edge, and nj/2.
#include <algorithm>
#include "io2d.hpp"
using namespace mesh;

static std::vector<int> list(const std::string& s) {
  std::vector<int> v; std::istringstream f(s); std::string t;
  while (std::getline(f, t, ',')) if (!t.empty()) v.push_back(std::stoi(t));
  return v;
}
static std::vector<int> bounds(std::vector<int> c, int n) {
  for (int x : c) if (x <= 0 || x >= n) throw std::runtime_error("cut position outside the mesh: " + std::to_string(x));
  c.push_back(0); c.push_back(n);
  std::sort(c.begin(), c.end()); c.erase(std::unique(c.begin(), c.end()), c.end());
  return c;
}

int main(int argc, char** argv) try {
  if (argc < 3) { std::fputs("usage: split2d <grid folder> <output folder> [--i N1,N2,..] [--j M1,..]   (cells; --j none for no j cut)\n", stderr); return 2; }
  refuse_same_folder(argv[1], argv[2]);
  Grid in = read_folder(argv[1]);
  int w = cmesh_wake_cells(in);
  const Block& B = in.blocks[0];
  const int N = B.ni - 1, M = B.nj - 1;
  std::vector<int> ci = {w, N / 2, N - w}, cj = {M / 2};
  for (int a = 3; a < argc; ++a) {
    std::string o = argv[a];
    if (a + 1 >= argc || (o != "--i" && o != "--j")) throw std::runtime_error("unknown option " + o);
    std::string v = argv[++a];
    (o == "--i" ? ci : cj) = v == "none" ? std::vector<int>{} : list(v);
  }
  std::vector<int> I = bounds(ci, N), J = bounds(cj, M);
  int nbi = int(I.size()) - 1, nbj = int(J.size()) - 1;
  if (in.level == "fine")
    for (auto* c : {&I, &J}) for (int x : *c) if (x % 6) throw std::runtime_error("on the fine level every cut must be a multiple of 6 cells, got " + std::to_string(x));
  auto num = [&](int a, int b) { return 1 + a + nbi * b; };

  Grid g; g.case_name = in.case_name; g.level = in.level; g.first_cell = in.first_cell;
  for (int b = 0; b < nbj; ++b) for (int a = 0; a < nbi; ++a) {
    Block q(I[a + 1] - I[a] + 1, J[b + 1] - J[b] + 1, 2);
    for (int k = 0; k < 2; ++k) for (int j = 0; j < q.nj; ++j) for (int i = 0; i < q.ni; ++i) q.at(i, j, k) = B.at(I[a] + i, J[b] + j, k);
    g.blocks.push_back(std::move(q));
  }
  // jmin: the wall in pieces, then the cut in pieces that end wherever either side has a block end
  for (int a = 0; a < nbi; ++a) {
    int lo = std::max(I[a], w), hi = std::min(I[a + 1], N - w);
    if (lo < hi) g.patches.push_back({"WALL", {num(a, 0), JMIN, 1, 2, lo - I[a] + 1, hi - I[a] + 1}, {}, false, "airfoil"});
  }
  std::vector<int> c = {0, w};
  for (int x : I) { if (x < w) c.push_back(x); if (N - x < w) c.push_back(N - x); }
  std::sort(c.begin(), c.end()); c.erase(std::unique(c.begin(), c.end()), c.end());
  auto block_of = [&](int cell) { return int(std::upper_bound(I.begin(), I.end(), cell) - I.begin()) - 1; };
  for (size_t n = 0; n + 1 < c.size(); ++n) {
    int s = c[n], e = c[n + 1], a = block_of(s), b = block_of(N - e);  // cells s..e-1 meet cells N-1-s .. N-e
    g.patches.push_back({"ONE_TO_ONE", {num(a, 0), JMIN, 1, 2, s - I[a] + 1, e - I[a] + 1},
                         {num(b, 0), JMIN, 1, 2, N - s - I[b] + 1, N - e - I[b] + 1}, false, ""});
  }
  for (int b = 0; b < nbj; ++b) for (int a = 0; a < nbi; ++a) {
    int id = num(a, b), ni = I[a + 1] - I[a] + 1, nj = J[b + 1] - J[b] + 1;
    if (a + 1 < nbi) g.patches.push_back({"ONE_TO_ONE", {id, IMAX, 1, nj, 1, 2}, {num(a + 1, b), IMIN, 1, nj, 1, 2}, false, ""});
    if (b + 1 < nbj) g.patches.push_back({"ONE_TO_ONE", {id, JMAX, 1, 2, 1, ni}, {num(a, b + 1), JMIN, 1, 2, 1, ni}, false, ""});
    else g.patches.push_back({"FARFIELD", {id, JMAX, 1, 2, 1, ni}, {}, false, ""});
    if (a == 0) g.patches.push_back({"FARFIELD", {id, IMIN, 1, nj, 1, 2}, {}, false, ""});
    if (a + 1 == nbi) g.patches.push_back({"FARFIELD", {id, IMAX, 1, nj, 1, 2}, {}, false, ""});
    g.patches.push_back({"Symmetry-Y", {id, KMIN, 1, ni, 1, nj}, {}, false, ""});
    g.patches.push_back({"Symmetry-Y", {id, KMAX, 1, ni, 1, nj}, {}, false, ""});
  }
  write_folder(g, argv[2]);
  std::printf("%s: %zu blocks, %lld cells\n", argv[2], g.blocks.size(), (long long)g.cells());
} catch (const std::exception& e) { std::fprintf(stderr, "split2d: %s\n", e.what()); return 1; }
