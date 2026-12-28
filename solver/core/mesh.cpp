#include "mesh.h"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>
#include "json.h"
#include "parallel.h"

static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "PLOT3D reader expects a little-endian machine");
[[noreturn]] static void fail(const std::string& m) { throw std::runtime_error(m); }
static std::string S(long v) { return std::to_string(v); }

const char* bc_name(int t) {
  static const char* n[] = {"WALL", "FARFIELD", "Symmetry-Y", "INFLOW_TOTAL", "OUTFLOW_PRESSURE", "SLIP_WALL"};
  return n[t];
}

// Map-file faces: 1 kmin, 2 kmax (i,j); 3 imin, 4 imax (j,k); 5 jmin, 6 jmax (k,i).
static void face_axes(int face, int& normal, int& side, int& prim, int& sec) {
  static const int nrm[] = {2, 2, 0, 0, 1, 1};
  normal = nrm[face - 1]; side = (face - 1) & 1;
  prim = (normal + 1) % 3; sec = (normal + 2) % 3;
}

static void read_plot3d(const std::string& path, Grid& g) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) fail("cannot open " + path);
  int64_t bytes = f.tellg(); f.seekg(0);
  int32_t nb = 0; f.read((char*)&nb, 4);
  if (!f || nb < 1 || nb > 100000)
    fail(path + ": block count is " + S(nb) + "; expected stream binary, little-endian, no record markers");
  std::vector<int32_t> dim(size_t(nb) * 3);
  f.read((char*)dim.data(), nb * 12);
  if (!f) fail(path + ": file ends inside the block sizes");
  int64_t need = 4 + 12 * int64_t(nb);
  for (int b = 0; b < nb; b++) {
    int64_t np = 1;
    for (int d = 0; d < 3; d++) {
      int n = dim[size_t(3 * b + d)];
      if (n < 2 || n > 100000) fail(path + ": block " + S(b + 1) + " has " + S(n) + " points in direction " + "ijk"[d]);
      np *= n;
    }
    if (np > 100000000) fail(path + ": block " + S(b + 1) + " is too large");
    need += 24 * np;
  }
  if (need != bytes) fail(path + ": file has " + S(bytes) + " bytes, the block sizes need " + S(need));
  for (int b = 0; b < nb; b++) {
    Block B; B.ni = dim[size_t(3 * b)] - 1; B.nj = dim[size_t(3 * b + 1)] - 1; B.nk = dim[size_t(3 * b + 2)] - 1;
    B.offset = 0;
    size_t np = size_t(B.ni + 1) * size_t(B.nj + 1) * size_t(B.nk + 1);
    for (auto* v : {&B.x, &B.y, &B.z}) {
      v->resize(np);
      f.read((char*)v->data(), std::streamsize(np * 8));
      if (!f) fail(path + ": read error in block " + S(b + 1));
      for (double a : *v) if (!std::isfinite(a)) fail(path + ": block " + S(b + 1) + " holds a NaN or infinite coordinate");
    }
    g.blocks.push_back(std::move(B));
  }
}

static int to_int(const std::string& s, const std::string& where) {
  char* e; long v = strtol(s.c_str(), &e, 10);
  if (s.empty() || *e || std::labs(v) > 1000000000L) fail(where + "expected an integer, found \"" + s + "\"");
  return int(v);
}

static void read_nmf(const std::string& path, Grid& g) {
  std::istringstream in(read_text(path));
  std::string line; int ln = 0; size_t state = 0;   // 0: number of blocks, 1..nb: sizes, then patches
  size_t nb = g.blocks.size();
  while (std::getline(in, line)) {
    ln++;
    size_t h = line.find_first_of("#!");
    if (h != std::string::npos) line.resize(h);
    for (char& c : line) if (c == '\'' || c == '"' || c == ',' || c == '\r' || c == '\t') c = ' ';
    std::istringstream ls(line); std::vector<std::string> t; std::string w;
    while (ls >> w) t.push_back(w);
    if (t.empty()) continue;
    std::string at = path + " line " + S(ln) + ": ";
    if (state == 0) {
      if (t.size() != 1 || to_int(t[0], at) != int(nb)) fail(at + "number of blocks differs from grid.x (" + S(long(nb)) + ")");
      state = 1; continue;
    }
    if (state <= nb) {
      if (t.size() != 4) fail(at + "expected: block ni nj nk");
      const Block& B = g.blocks[state - 1];
      if (to_int(t[0], at) != int(state)) fail(at + "blocks must be listed in order");
      if (to_int(t[1], at) != B.ni + 1 || to_int(t[2], at) != B.nj + 1 || to_int(t[3], at) != B.nk + 1)
        fail(at + "size of block " + S(long(state)) + " differs from grid.x");
      state++; continue;
    }
    std::string type = t[0]; for (char& c : type) c = char(toupper(c));
    if (type == "ONE_TO_ONE") {
      if (t.size() != 14) fail(at + "ONE_TO_ONE needs 12 integers and TRUE or FALSE");
      Join J; J.line = ln;
      for (int s = 0; s < 2; s++) {
        size_t o = size_t(1 + 6 * s);
        J.block[s] = to_int(t[o], at) - 1; J.face[s] = to_int(t[o + 1], at);
        for (size_t q = 0; q < 4; q++) J.r[s][q] = to_int(t[o + 2 + q], at);
      }
      std::string sw = t[13]; for (char& c : sw) c = char(toupper(c));
      if (sw != "TRUE" && sw != "FALSE") fail(at + "Swap must be TRUE or FALSE");
      J.swap = sw == "TRUE";
      g.joins.push_back(J); continue;
    }
    Patch P; P.line = ln; P.type = -1;
    for (int q = 0; q <= BC_SLIP_WALL; q++) {
      std::string n = bc_name(q); for (char& c : n) c = char(toupper(c));
      if (n == type) P.type = q;
    }
    if (type == "POLE_DIR1" || type == "POLE_DIR2") fail(at + "collapsed edges (" + type + ") are not supported by this solver");
    if (P.type < 0) fail(at + "unknown boundary type \"" + t[0] + "\"");
    if (t.size() != 7) fail(at + type + " needs 6 integers: block face s1 e1 s2 e2");
    P.block = to_int(t[1], at) - 1; P.face = to_int(t[2], at);
    for (size_t q = 0; q < 4; q++) P.r[q] = to_int(t[3 + q], at);
    P.name = bc_name(P.type);
    g.patches.push_back(P);
  }
  if (state <= nb) fail(path + ": file ends before all block sizes were read");
}

Grid read_grid(const std::string& dir) {
  Grid g;
  read_plot3d(dir + "/grid.x", g);
  read_nmf(dir + "/grid.nmf", g);
  std::string jp = dir + "/grid.json";
  Json j = read_json(jp);
  if (!j.has("wall_names") || j.at("wall_names").type != Json::Array) fail(jp + ": wall_names (a list) is missing");
  for (auto& n : j.at("wall_names").arr) {
    if (n.type != Json::String) fail(jp + ": wall_names must hold strings");
    if (n.str.find_first_of(",\"\n") != std::string::npos) fail(jp + ": wall name must not hold commas or quotes");
    g.wall_names.push_back(n.str);
  }
  try { check_and_link(g); } catch (std::exception& e) { fail(dir + ": " + e.what()); }
  return g;
}

void check_and_link(Grid& g) {
  int nb = int(g.blocks.size());
  long total = 0; g.interior = 0;
  for (auto& B : g.blocks) {
    B.offset = int(total); total += B.size(); g.interior += long(B.ni) * B.nj * B.nk;
    if (total > 2000000000L) fail("mesh too large for 32-bit indices");
  }
  g.total = int(total);

  // Coverage counters, one per cell face on each of the six block sides.
  std::vector<std::vector<int>> cover(size_t(nb) * 6);
  for (int b = 0; b < nb; b++) for (int f = 1; f <= 6; f++) {
    int n, s, p, q; face_axes(f, n, s, p, q);
    cover[size_t(b * 6 + f - 1)].assign(size_t(g.blocks[size_t(b)].n(p) * g.blocks[size_t(b)].n(q)), 0);
  }
  auto check_range = [&](int b, int f, const int* r, const std::string& at) {
    if (b < 0 || b >= nb) fail(at + "block " + S(b + 1) + " does not exist");
    if (f < 1 || f > 6) fail(at + "face " + S(f) + " is not 1..6");
    int n, s, p, q; face_axes(f, n, s, p, q);
    int np[2] = {g.blocks[size_t(b)].n(p) + 1, g.blocks[size_t(b)].n(q) + 1};
    for (int a = 0; a < 2; a++) {
      if (r[2 * a] < 1 || r[2 * a] > np[a] || r[2 * a + 1] < 1 || r[2 * a + 1] > np[a])
        fail(at + "range " + S(r[2 * a]) + ".." + S(r[2 * a + 1]) + " is outside 1.." + S(np[a]) + " on block " + S(b + 1) + " face " + S(f));
      if (r[2 * a] == r[2 * a + 1]) fail(at + "range " + S(r[2 * a]) + ".." + S(r[2 * a + 1]) + " holds no cell");
    }
  };
  // Lower cell index (from 0) of step a in a point range that may run backwards.
  auto cell_of = [](int s, int e, int a) { return e > s ? s - 1 + a : s - 2 - a; };
  auto pnt_of = [](int s, int e, int a) { return e > s ? s - 1 + a : s - 1 - a; };
  auto mark = [&](int b, int f, int cp, int cq, const std::string& at) {
    int n, s, p, q; face_axes(f, n, s, p, q);
    const Block& B = g.blocks[size_t(b)];
    int& c = cover[size_t(b * 6 + f - 1)][size_t(cp + B.n(p) * cq)];
    if (c++) fail(at + "block " + S(b + 1) + " face " + S(f) + ", cell (" + S(cp + 1) + "," + S(cq + 1) + ") is covered more than once");
  };

  size_t walls = 0;
  for (auto& P : g.patches) {
    std::string at = "map line " + S(P.line) + ": ";
    check_range(P.block, P.face, P.r, at);
    if (P.type == BC_WALL) {
      if (walls >= g.wall_names.size()) fail("grid.json lists " + S(long(g.wall_names.size())) + " wall_names, the map file has more WALL lines");
      P.name = g.wall_names[walls++];
    }
    for (int b = 0; b < std::abs(P.r[3] - P.r[2]); b++) for (int a = 0; a < std::abs(P.r[1] - P.r[0]); a++)
      mark(P.block, P.face, cell_of(P.r[0], P.r[1], a), cell_of(P.r[2], P.r[3], b), at);
  }
  if (walls != g.wall_names.size()) fail("grid.json lists " + S(long(g.wall_names.size())) + " wall_names, the map file has " + S(long(walls)) + " WALL lines");

  g.ghost_dst.clear(); g.ghost_src.clear();
  for (auto& J : g.joins) {
    std::string at = "map line " + S(J.line) + ": ";
    for (int s = 0; s < 2; s++) check_range(J.block[s], J.face[s], J.r[s], at);
    int n1[2] = {std::abs(J.r[0][1] - J.r[0][0]), std::abs(J.r[0][3] - J.r[0][2])};
    int n2[2] = {std::abs(J.r[1][1] - J.r[1][0]), std::abs(J.r[1][3] - J.r[1][2])};
    if (n1[0] != n2[J.swap] || n1[1] != n2[!J.swap]) fail(at + "the two sides of the join differ in size (Swap " + (J.swap ? "TRUE" : "FALSE") + ")");
    int nrm[2], side[2], pr[2], se[2];
    const Block* B[2];
    for (int s = 0; s < 2; s++) { face_axes(J.face[s], nrm[s], side[s], pr[s], se[s]); B[s] = &g.blocks[size_t(J.block[s])]; }
    // (a, b) counts along the primary and secondary direction of side 0.
    for (int b = 0; b <= n1[1]; b++) for (int a = 0; a <= n1[0]; a++) {
      double X[2][3]; int id[2][3];
      for (int s = 0; s < 2; s++) {
        int u = s && J.swap ? b : a, v = s && J.swap ? a : b;
        id[s][nrm[s]] = side[s] ? B[s]->n(nrm[s]) : 0;
        id[s][pr[s]] = pnt_of(J.r[s][0], J.r[s][1], u); id[s][se[s]] = pnt_of(J.r[s][2], J.r[s][3], v);
        size_t p = size_t(B[s]->pt(id[s][0], id[s][1], id[s][2]));
        X[s][0] = B[s]->x[p]; X[s][1] = B[s]->y[p]; X[s][2] = B[s]->z[p];
      }
      if (X[0][0] != X[1][0] || X[0][1] != X[1][1] || X[0][2] != X[1][2]) {
        char m[400];
        snprintf(m, sizeof m, "join points differ: block %d (%d,%d,%d) = (%.17g, %.17g, %.17g), block %d (%d,%d,%d) = (%.17g, %.17g, %.17g)",
                 J.block[0] + 1, id[0][0] + 1, id[0][1] + 1, id[0][2] + 1, X[0][0], X[0][1], X[0][2],
                 J.block[1] + 1, id[1][0] + 1, id[1][1] + 1, id[1][2] + 1, X[1][0], X[1][1], X[1][2]);
        fail(at + m);
      }
    }
    for (int s = 0; s < 2; s++) if (B[s]->n(nrm[s]) < 2) fail(at + "block " + S(J.block[s] + 1) + " has fewer than 2 cells normal to the join");
    for (int b = 0; b < n1[1]; b++) for (int a = 0; a < n1[0]; a++) {
      int id[2][3];
      for (int s = 0; s < 2; s++) {
        int u = s && J.swap ? b : a, v = s && J.swap ? a : b;
        id[s][pr[s]] = cell_of(J.r[s][0], J.r[s][1], u); id[s][se[s]] = cell_of(J.r[s][2], J.r[s][3], v);
        mark(J.block[s], J.face[s], id[s][pr[s]], id[s][se[s]], at);
      }
      for (int s = 0; s < 2; s++) for (int l = 0; l < 2; l++) {
        int o = 1 - s, G[3], D[3];
        for (int c = 0; c < 3; c++) { G[c] = id[s][c]; D[c] = id[o][c]; }
        G[nrm[s]] = side[s] ? B[s]->n(nrm[s]) + l : -1 - l;
        D[nrm[o]] = side[o] ? B[o]->n(nrm[o]) - 1 - l : l;
        g.ghost_dst.push_back(B[s]->cell(G[0], G[1], G[2]));
        g.ghost_src.push_back(B[o]->cell(D[0], D[1], D[2]));
      }
    }
  }
  for (int b = 0; b < nb; b++) for (int f = 1; f <= 6; f++) {
    int n, s, p, q; face_axes(f, n, s, p, q);
    auto& c = cover[size_t(b * 6 + f - 1)];
    long miss = 0, first = -1;
    for (size_t i = 0; i < c.size(); i++) if (!c[i]) { miss++; if (first < 0) first = long(i); }
    int np = g.blocks[size_t(b)].n(p);
    if (miss) fail("block " + S(b + 1) + " face " + S(f) + ": " + S(miss) + " cell faces have no boundary condition, first at (" + S(first % np + 1) + "," + S(first / np + 1) + ")");
  }

  // 2-D: one cell in k everywhere and all k sides Symmetry-Y.
  int thin = 0;
  for (auto& B : g.blocks) thin += B.nk == 1;
  g.two_d = thin == nb;
  if (thin && !g.two_d) fail("some blocks have one cell in k and others more; 2-D and 3-D blocks cannot be mixed");
  if (g.two_d) {
    for (auto& J : g.joins) for (int s = 0; s < 2; s++) if (J.face[s] <= 2) fail("map line " + S(J.line) + ": 2-D mesh joined on a k face");
    for (auto& P : g.patches) if (P.face <= 2 && P.type != BC_SYMMETRY)
      fail("map line " + S(P.line) + ": the k faces of a 2-D mesh must be Symmetry-Y, found " + bc_name(P.type));
  }
  g.bfaces.clear();
  for (size_t ip = 0; ip < g.patches.size(); ip++) {
    const Patch& P = g.patches[ip]; const Block& B = g.blocks[size_t(P.block)];
    std::string at = "map line " + S(P.line) + ": ";
    int n, s, p, q; face_axes(P.face, n, s, p, q);
    if (P.type == BC_SYMMETRY) {   // the plane must be y = constant
      double y0 = 0, scale = 0; bool first = true; double dev = 0;
      for (int b = std::min(P.r[2], P.r[3]); b <= std::max(P.r[2], P.r[3]); b++) for (int a = std::min(P.r[0], P.r[1]); a <= std::max(P.r[0], P.r[1]); a++) {
        int id[3]; id[n] = s ? B.n(n) : 0; id[p] = a - 1; id[q] = b - 1;
        size_t t = size_t(B.pt(id[0], id[1], id[2]));
        if (first) { y0 = B.y[t]; first = false; }
        dev = std::max(dev, std::fabs(B.y[t] - y0));
        scale = std::max({scale, std::fabs(B.x[t]), std::fabs(B.z[t]), 1.0});
      }
      if (dev > 1e-9 * scale) fail(at + "Symmetry-Y patch is not a plane y = constant (deviation " + std::to_string(dev) + ")");
    }
    if (g.two_d && n == 2) continue;
    if (B.n(n) < 2) fail(at + "block " + S(P.block + 1) + " has fewer than 2 cells normal to this boundary");
    for (int b = std::min(P.r[2], P.r[3]); b < std::max(P.r[2], P.r[3]); b++) for (int a = std::min(P.r[0], P.r[1]); a < std::max(P.r[0], P.r[1]); a++) {
      int id[3]; id[n] = s ? B.n(n) - 1 : 0; id[p] = a - 1; id[q] = b - 1;
      BFace F; F.cell = B.cell(id[0], id[1], id[2]); F.dir = n; F.side = s;
      F.inward = s ? -B.stride(n) : B.stride(n); F.face = s ? F.cell + B.stride(n) : F.cell;
      F.type = P.type; F.patch = int(ip);
      g.bfaces.push_back(F);
    }
  }
}

struct V3 { double x, y, z; };
static V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static V3 operator*(double s, V3 a) { return {s * a.x, s * a.y, s * a.z}; }
static double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

Metrics compute_metrics(const Grid& g) {
  Metrics m; size_t N = size_t(g.total);
  for (int d = 0; d < 3; d++) { for (int c = 0; c < 3; c++) { m.s[d][c].assign(N, 0); m.d[d][c].assign(N, 0); } m.w[d].assign(N, 0.5); m.c[d].assign(N, 0); }
  m.vol.assign(N, 1); m.dist.assign(N, 1e10);
  Arr<double> fc[3][3];
  for (auto& a : fc) for (auto& v : a) v.assign(N, 0);

  for (size_t bi = 0; bi < g.blocks.size(); bi++) {
    const Block& B = g.blocks[bi];
    auto P = [&](int i, int j, int k) { size_t p = size_t(B.pt(i, j, k)); return V3{B.x[p], B.y[p], B.z[p]}; };
    parallel_range(size_t(B.nk + 1), [&](size_t kb, size_t ke) {
      for (int k = int(kb); k < int(ke); k++) for (int j = 0; j <= B.nj; j++) for (int i = 0; i <= B.ni; i++) {
        size_t c = size_t(B.cell(i, j, k));
        for (int d = 0; d < 3; d++) {
          int id[3] = {i, j, k}, u = (d + 1) % 3, v = (d + 2) % 3;
          if (id[u] >= B.n(u) || id[v] >= B.n(v)) continue;
          int e[3] = {0, 0, 0}, f[3] = {0, 0, 0}; e[u] = 1; f[v] = 1;
          V3 a = P(i, j, k), b = P(i + e[0], j + e[1], k + e[2]), q = P(i + f[0], j + f[1], k + f[2]);
          V3 r = P(i + e[0] + f[0], j + e[1] + f[1], k + e[2] + f[2]);
          V3 s = 0.5 * cross(r - a, q - b), x = 0.25 * (a + b + q + r);
          m.s[d][0][c] = s.x; m.s[d][1][c] = s.y; m.s[d][2][c] = s.z;
          fc[d][0][c] = x.x; fc[d][1][c] = x.y; fc[d][2][c] = x.z;
        }
      }
    }, 1);
    // Centres and volumes. Volume = (1/3) sum of r.n dA over the faces, each split into 4 triangles about its centre;
    // r is measured from the cell centre so that thin cells keep full accuracy.
    std::vector<long> badk(size_t(B.nk), 0), firstk(size_t(B.nk), -1), zerok(size_t(B.nk), -1);
    std::vector<double> worstk(size_t(B.nk), 1e300);
    parallel_range(size_t(B.nk), [&](size_t kb, size_t ke) {
      for (int k = int(kb); k < int(ke); k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
        V3 o{0, 0, 0};
        for (int q = 0; q < 8; q++) o = o + 0.125 * P(i + (q & 1), j + ((q >> 1) & 1), k + (q >> 2));
        double V = 0;
        for (int d = 0; d < 3; d++) for (int sd = 0; sd < 2; sd++) {
          int id[3] = {i, j, k}, u = (d + 1) % 3, v = (d + 2) % 3; id[d] += sd;
          int e[3] = {0, 0, 0}, f[3] = {0, 0, 0}; e[u] = 1; f[v] = 1;
          V3 a[4] = {P(id[0], id[1], id[2]) - o, P(id[0] + e[0], id[1] + e[1], id[2] + e[2]) - o,
                     P(id[0] + e[0] + f[0], id[1] + e[1] + f[1], id[2] + e[2] + f[2]) - o, P(id[0] + f[0], id[1] + f[1], id[2] + f[2]) - o};
          V3 x = 0.25 * (a[0] + a[1] + a[2] + a[3]);
          double t = 0;
          for (int q = 0; q < 4; q++) t += dot(x, cross(a[q], a[(q + 1) % 4]));   // 6 * signed volume of each tetrahedron
          V += (sd ? 1 : -1) * t / 6;
          V3 s = 0.5 * cross(a[2] - a[0], a[3] - a[1]);
          if (!(dot(s, s) > 0) && zerok[size_t(k)] < 0) zerok[size_t(k)] = i + long(B.ni) * j;
        }
        size_t c = size_t(B.cell(i, j, k));
        m.vol[c] = V; m.c[0][c] = o.x; m.c[1][c] = o.y; m.c[2][c] = o.z;
        if (!(V > 0)) { if (!badk[size_t(k)]++) firstk[size_t(k)] = i + long(B.ni) * j; }
        if (V < worstk[size_t(k)]) worstk[size_t(k)] = V;
      }
    }, 1);
    long bad = 0; double worst = 1e300; std::string where;
    for (int k = 0; k < B.nk; k++) {
      auto pos = [&](long f) { return "(" + S(f % B.ni + 1) + "," + S(f / B.ni + 1) + "," + S(k + 1) + ")"; };
      if (badk[size_t(k)] && !bad) where = pos(firstk[size_t(k)]);
      bad += badk[size_t(k)]; worst = std::min(worst, worstk[size_t(k)]);
      if (!badk[size_t(k)] && zerok[size_t(k)] >= 0) fail("block " + S(long(bi) + 1) + " cell " + pos(zerok[size_t(k)]) + " has a collapsed face (zero area); not supported");
    }
    if (bad == long(B.ni) * B.nj * B.nk) fail("block " + S(long(bi) + 1) + " is left-handed: all volumes are negative");
    if (bad) { char t[80]; snprintf(t, sizeof t, "%.3e", worst); fail("block " + S(long(bi) + 1) + ": " + S(bad) + " cells with non-positive volume, first at " + where + ", smallest " + t); }
  }
  // Ghost centres and volumes: copy across joins, mirror in the face plane elsewhere.
  for (size_t i = 0; i < g.ghost_dst.size(); i++) {
    size_t a = size_t(g.ghost_dst[i]), b = size_t(g.ghost_src[i]);
    m.vol[a] = m.vol[b]; for (int c = 0; c < 3; c++) m.c[c][a] = m.c[c][b];
  }
  for (auto& F : g.bfaces) {
    size_t f = size_t(F.face);
    V3 s{m.s[F.dir][0][f], m.s[F.dir][1][f], m.s[F.dir][2][f]}, x{fc[F.dir][0][f], fc[F.dir][1][f], fc[F.dir][2][f]};
    double s2 = dot(s, s);
    for (int l = 0; l < 2; l++) {
      size_t in = size_t(F.cell + l * F.inward), gh = size_t(F.cell - (l + 1) * F.inward);
      V3 c{m.c[0][in], m.c[1][in], m.c[2][in]};
      V3 r = c + (2 * dot(x - c, s) / s2) * s;
      m.c[0][gh] = r.x; m.c[1][gh] = r.y; m.c[2][gh] = r.z; m.vol[gh] = m.vol[in];
    }
  }
  for (auto& B : g.blocks) for (int d = 0; d < (g.two_d ? 2 : 3); d++) {
    int st = B.stride(d);
    for (int k = 0; k < B.nk + (d == 2); k++) for (int j = 0; j < B.nj + (d == 1); j++) for (int i = 0; i < B.ni + (d == 0); i++) {
      size_t f = size_t(B.cell(i, j, k)), l = f - size_t(st);
      V3 s{m.s[d][0][f], m.s[d][1][f], m.s[d][2][f]};
      double a = 0, b = 0, sc[3] = {s.x, s.y, s.z};
      for (int c = 0; c < 3; c++) {
        m.d[d][c][f] = m.c[c][f] - m.c[c][l];
        a += (fc[d][c][f] - m.c[c][l]) * sc[c]; b += (m.c[c][f] - fc[d][c][f]) * sc[c];
      }
      a = std::fabs(a); b = std::fabs(b);
      if (a + b > 0) m.w[d][f] = b / (a + b);
    }
  }
  return m;
}

// ---- wall distance: tree of boxes over triangles, 4 triangles per wall face about its centre ----
struct Tri { V3 a, b, c; };
struct Node { double lo[3], hi[3]; int first, count, right; };

static double tri_dist2(V3 p, const Tri& t) {   // closest point on a triangle, by Voronoi regions
  V3 ab = t.b - t.a, ac = t.c - t.a, ap = p - t.a;
  double d1 = dot(ab, ap), d2 = dot(ac, ap);
  if (d1 <= 0 && d2 <= 0) return dot(ap, ap);
  V3 bp = p - t.b; double d3 = dot(ab, bp), d4 = dot(ac, bp);
  if (d3 >= 0 && d4 <= d3) return dot(bp, bp);
  double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0) { V3 r = ap - (d1 / (d1 - d3)) * ab; return dot(r, r); }
  V3 cp = p - t.c; double d5 = dot(ab, cp), d6 = dot(ac, cp);
  if (d6 >= 0 && d5 <= d6) return dot(cp, cp);
  double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0) { V3 r = ap - (d2 / (d2 - d6)) * ac; return dot(r, r); }
  double va = d3 * d6 - d5 * d4;
  if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { V3 r = bp - ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (t.c - t.b); return dot(r, r); }
  V3 n = cross(ab, ac); double h = dot(ap, n);
  return h * h / dot(n, n);
}

void compute_wall_distance(const Grid& g, Metrics& m) {
  std::vector<Tri> tr;
  for (auto& P : g.patches) if (P.type == BC_WALL) {
    const Block& B = g.blocks[size_t(P.block)];
    int n, s, p, q; face_axes(P.face, n, s, p, q);
    for (int b = std::min(P.r[2], P.r[3]); b < std::max(P.r[2], P.r[3]); b++) for (int a = std::min(P.r[0], P.r[1]); a < std::max(P.r[0], P.r[1]); a++) {
      V3 v[4];
      for (int e = 0; e < 4; e++) {
        int id[3]; id[n] = s ? B.n(n) : 0; id[p] = a - 1 + (e == 1 || e == 2); id[q] = b - 1 + (e >= 2);
        size_t t = size_t(B.pt(id[0], id[1], id[2])); v[e] = {B.x[t], B.y[t], B.z[t]};
      }
      V3 o = 0.25 * (v[0] + v[1] + v[2] + v[3]);
      for (int e = 0; e < 4; e++) tr.push_back({o, v[e], v[(e + 1) % 4]});
    }
  }
  if (tr.empty()) return;
  std::vector<Node> nd;
  std::function<int(int, int)> build = [&](int b, int e) -> int {
    int id = int(nd.size()); nd.push_back({});
    Node N; for (int c = 0; c < 3; c++) { N.lo[c] = 1e300; N.hi[c] = -1e300; }
    double cl[3] = {1e300, 1e300, 1e300}, ch[3] = {-1e300, -1e300, -1e300};
    for (int i = b; i < e; i++) {
      const Tri& t = tr[size_t(i)];
      for (V3 v : {t.a, t.b, t.c}) { double w[3] = {v.x, v.y, v.z}; for (int c = 0; c < 3; c++) { N.lo[c] = std::min(N.lo[c], w[c]); N.hi[c] = std::max(N.hi[c], w[c]); } }
      double w[3] = {t.a.x, t.a.y, t.a.z}; for (int c = 0; c < 3; c++) { cl[c] = std::min(cl[c], w[c]); ch[c] = std::max(ch[c], w[c]); }
    }
    N.first = b; N.count = e - b; N.right = 0;
    if (e - b > 8) {
      int ax = 0; for (int c = 1; c < 3; c++) if (ch[c] - cl[c] > ch[ax] - cl[ax]) ax = c;
      int mid = (b + e) / 2;
      std::nth_element(tr.begin() + b, tr.begin() + mid, tr.begin() + e, [ax](const Tri& p, const Tri& q) {
        double u[3] = {p.a.x, p.a.y, p.a.z}, v[3] = {q.a.x, q.a.y, q.a.z}; return u[ax] < v[ax]; });
      N.count = 0; build(b, mid); N.right = build(mid, e);
    }
    nd[size_t(id)] = N;
    return id;
  };
  build(0, int(tr.size()));
  auto box2 = [](const Node& N, const double* p) {
    double r = 0; for (int c = 0; c < 3; c++) { double t = std::max({N.lo[c] - p[c], 0.0, p[c] - N.hi[c]}); r += t * t; } return r; };
  for (auto& B : g.blocks) parallel_range(size_t(B.nk) * size_t(B.nj), [&](size_t b, size_t e) {
    for (size_t r = b; r < e; r++) for (int i = 0; i < B.ni; i++) {
      size_t c = size_t(B.cell(i, int(r) % B.nj, int(r) / B.nj));
      double p[3] = {m.c[0][c], m.c[1][c], m.c[2][c]}, best = 1e300;
      int st[128], n = 0; st[n++] = 0;
      while (n) {
        const Node& N = nd[size_t(st[--n])];
        if (box2(N, p) >= best) continue;
        if (N.count) { for (int t = N.first; t < N.first + N.count; t++) best = std::min(best, tri_dist2({p[0], p[1], p[2]}, tr[size_t(t)])); continue; }
        int l = int(&N - nd.data()) + 1, h = N.right;
        if (box2(nd[size_t(l)], p) < box2(nd[size_t(h)], p)) std::swap(l, h);
        st[n++] = l; st[n++] = h;
      }
      m.dist[c] = std::sqrt(best);
    }
  }, 4);
  for (size_t i = 0; i < g.ghost_dst.size(); i++) m.dist[size_t(g.ghost_dst[i])] = m.dist[size_t(g.ghost_src[i])];
}
