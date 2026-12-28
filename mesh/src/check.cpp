// Independent mesh checker: bin/check <grid folder>
// Reads grid.x and grid.nmf (PLAN.md 5.4), applies the quality gate (PLAN.md 6.5), writes grid.json.
// A grid.json made by another tool (no gen.json beside it, no "checked_by" entry) is kept: its wall names are
// used and the results go to check.json instead.
// Exit code: 0 gate passed, 1 gate failed, 2 wrong use or the result file could not be written.
// It deliberately shares no code with the writer (grid.hpp).
//
// Definitions
//   near the wall   the first third of the cell layers (rounded up) counted from a WALL face, along the
//                   index direction that leaves that face, inside the same block
//   angle           at each of the 8 corners of a cell, between each two of the 3 edges that meet there,
//                   folded to 0..90 degrees (170 counts as 10); the cell's angle is the smallest of the 24
//   tetrahedra      (a) the 8 corner tetrahedra (a corner and its 3 neighbours) must all be positive;
//                   (b) splits into 6 tetrahedra around each of the 4 main diagonals: at least one split
//                   must be all positive. Such splits cut opposite faces along parallel diagonals, so a
//                   thin cell on a curved, warped wall is not failed merely for being curved. The usual
//                   5-tetrahedra split cuts them along crossed diagonals and would fail such cells.
//   hexahedron      exact volume with bilinear faces = mean of the four 6-tetrahedra splits
//   growth          ratio of neighbouring edge lengths along a grid line leaving the wall, larger over smaller
//   first cell      per wall cell: mean over the 4 edges leaving the wall of their component along the wall normal
// Reported block, i, j, k start at 1; cell i lies between points i and i+1.
#include <mach-o/dyld.h>
#include <sys/stat.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr double kAngleNear = 20, kAngleElse = 10, kGrowth = 1.2, kPlaneTol = 1e-12;
constexpr double kAngleTol = 1e-6, kGrowthTol = 1e-6;  // round-off allowance for grids built exactly on a limit
constexpr int64_t kMaxCells = 5000000, kWarnCells = 4800000;
constexpr int64_t kMaxDisplay = 15000000;  // only for the case crm_wbt_display, the largest mesh this computer can run
constexpr double kDeg = 180 / M_PI;
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr size_t kKeep = 20;  // failing places listed per check

struct V { double x, y, z; };
V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V operator*(double s, V a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double norm(V a) { return std::sqrt(dot(a, a)); }

struct Block {
  int n[3] = {0, 0, 0};
  std::vector<double> c[3];
  std::vector<uint8_t> near;  // per cell
  size_t pid(int i, int j, int k) const { return i + size_t(n[0]) * (j + size_t(n[1]) * k); }
  size_t cid(int i, int j, int k) const { return i + size_t(n[0] - 1) * (j + size_t(n[1] - 1) * k); }
  V p(size_t m) const { return {c[0][m], c[1][m], c[2][m]}; }
  V p(const int* q) const { return p(pid(q[0], q[1], q[2])); }
  int64_t cells() const { return int64_t(n[0] - 1) * (n[1] - 1) * (n[2] - 1); }
  V centre(int i, int j, int k) const {
    V s{0, 0, 0};
    for (int m = 0; m < 8; ++m) s = s + p(pid(i + (m & 1), j + ((m >> 1) & 1), k + (m >> 2)));
    return 0.125 * s;
  }
};

struct Side { int b = 0, f = 0, r[4] = {0, 0, 0, 0}; };  // b from 0; f and the ranges as in the file
struct Patch { std::string type; Side a, b; bool swap = false; int line = 0; };

// face -> constant index direction, primary, secondary
const int kAxis[7] = {-1, 2, 2, 0, 0, 1, 1}, kPrim[7] = {-1, 0, 0, 1, 1, 2, 2}, kSec[7] = {-1, 1, 1, 2, 2, 0, 0};
const char* kFaceName[7] = {"", "kmin", "kmax", "imin", "imax", "jmin", "jmax"};
const char* kTypes[] = {"WALL", "FARFIELD", "Symmetry-Y", "ONE_TO_ONE", "POLE_DIR1", "POLE_DIR2",
                        "SLIP_WALL", "INFLOW_TOTAL", "OUTFLOW_PRESSURE"};
bool is_max(int f) { return f % 2 == 0; }

struct Loc { int b = -1, i = 0, j = 0, k = 0; double v = 0; V x{0, 0, 0}; std::string note; };

// Extreme value plus every violation (counted; the worst kKeep are kept). sign +1: small is bad; -1: large is bad.
struct Track {
  double sign = 1;
  Loc worst;
  int64_t bad = 0, excused = 0;
  std::vector<Loc> list;
  int lo[4] = {INT32_MAX, INT32_MAX, INT32_MAX, INT32_MAX}, hi[4] = {-1, -1, -1, -1};
  explicit Track(double s = 1) : sign(s) {}
  bool worse(const Loc& a, const Loc& b) const { return sign * a.v < sign * b.v; }
  void see(const Loc& l) { if (worst.b < 0 || worse(l, worst)) worst = l; }
  void keep(const Loc& l) {
    if (list.size() == kKeep && !worse(l, list.back())) return;
    list.insert(std::upper_bound(list.begin(), list.end(), l, [&](auto& a, auto& b) { return worse(a, b); }), l);
    if (list.size() > kKeep) list.pop_back();
  }
  void fail(const Loc& l) {
    ++bad;
    int q[4] = {l.b, l.i, l.j, l.k};
    for (int m = 0; m < 4; ++m) { lo[m] = std::min(lo[m], q[m]); hi[m] = std::max(hi[m], q[m]); }
    keep(l);
  }
  void merge(const Track& o) {
    if (o.worst.b >= 0) see(o.worst);
    bad += o.bad; excused += o.excused;
    for (int m = 0; m < 4; ++m) { lo[m] = std::min(lo[m], o.lo[m]); hi[m] = std::max(hi[m], o.hi[m]); }
    for (auto& l : o.list) keep(l);
  }
};

std::string num(double v) {
  if (!std::isfinite(v)) return "null";
  char s[40]; std::snprintf(s, sizeof s, "%.10g", v); return s;
}
std::string str(int64_t v) { return std::to_string(v); }
std::string quote(const std::string& s) {
  std::string o = "\"";
  for (unsigned char c : s) {
    if (c == '"' || c == '\\') { o += '\\'; o += char(c); }
    else if (c < 32) { char t[8]; std::snprintf(t, sizeof t, "\\u%04x", c); o += t; }
    else o += char(c);
  }
  return o + '"';
}
std::string json(const Loc& l) {
  if (l.b < 0) return "null";
  std::string s = "{\"value\": " + num(l.v) + ", \"block\": " + str(l.b + 1) + ", \"i\": " + str(l.i + 1) + ", \"j\": " + str(l.j + 1) +
                  ", \"k\": " + str(l.k + 1) + ", \"x\": " + num(l.x.x) + ", \"y\": " + num(l.x.y) + ", \"z\": " + num(l.x.z);
  if (!l.note.empty()) s += ", \"note\": " + quote(l.note);
  return s + "}";
}
std::string text(const Loc& l) {
  if (l.b < 0) return "";
  char s[200];
  std::snprintf(s, sizeof s, " at block %d (%d,%d,%d) x=%.6g y=%.6g z=%.6g", l.b + 1, l.i + 1, l.j + 1, l.k + 1, l.x.x, l.x.y, l.x.z);
  return s;
}
std::string violations(const Track& t) {
  std::string s = "\"worst\": " + json(t.worst) + ", \"violations\": " + str(t.bad) + ", \"excused\": " + str(t.excused);
  if (t.bad) {
    const char* nm[4] = {"block", "i", "j", "k"};
    s += ", \"violation_range\": {";
    for (int m = 0; m < 4; ++m) s += std::string(m ? ", " : "") + "\"" + nm[m] + "\": [" + str(t.lo[m] + 1) + ", " + str(t.hi[m] + 1) + "]";
    s += "}, \"listed\": [";
    for (size_t m = 0; m < t.list.size(); ++m) s += (m ? ", " : "") + json(t.list[m]);
    s += "]";
  }
  return s;
}

enum State { NOT_RUN, NA, FAIL, PASS };
struct Check { std::string name; State state; std::string detail, extra; };
struct Exempt { int b, r[6]; std::string reason; };  // cell ranges, starting at 1

struct Checker {
  std::string dir, case_name, level, out_name = "grid.json";
  std::vector<Block> blocks;
  std::vector<Patch> patches;
  std::vector<Exempt> exempt;
  std::vector<Check> checks;
  std::vector<std::string> warnings, wall_names;
  double target = 0;
  bool two_d = false;
  std::string info;  // further JSON members

  void add(const std::string& n, State s, const std::string& d, const std::string& extra = "") { checks.push_back({n, s, d, extra}); }
  static State ok(bool b) { return b ? PASS : FAIL; }

  bool excused(int b, int i, int j, int k) const {
    int q[3] = {i + 1, j + 1, k + 1};
    for (auto& e : exempt) {
      bool in = e.b == b + 1;
      for (int m = 0; m < 3; ++m) in = in && q[m] >= e.r[2 * m] && q[m] <= e.r[2 * m + 1];
      if (in) return true;
    }
    return false;
  }

  bool read_grid() {
    std::string path = dir + "/grid.x";
    struct stat st{};
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f || fstat(fileno(f), &st) != 0) { if (f) std::fclose(f); add("file_size", FAIL, "cannot open " + path); return false; }
    auto stop = [&](const std::string& why) { std::fclose(f); blocks.clear(); add("file_size", FAIL, why); return false; };
    int32_t nb = 0;
    if (std::fread(&nb, 4, 1, f) != 1 || nb < 1 || int64_t(nb) * 12 + 4 > st.st_size) return stop("bad number of blocks: " + str(nb));
    blocks.resize(nb);
    double want = 4 + 12.0 * nb;  // a double cannot overflow here and is exact far beyond any accepted size
    for (auto& b : blocks) {
      int32_t d[3];
      if (std::fread(d, 4, 3, f) != 3) return stop("file ends inside the header");
      for (int m = 0; m < 3; ++m) { if (d[m] < 2) return stop("a block has fewer than 2 points in one direction"); b.n[m] = d[m]; }
      want += 24.0 * d[0] * d[1] * d[2];
    }
    char msg[160];
    std::snprintf(msg, sizeof msg, "%lld bytes, header asks for %.0f", (long long)st.st_size, want);
    if (want != double(st.st_size)) return stop(msg);
    if (want > 1.5e9) return stop(std::string(msg) + "; too large for this checker");
    Track nan;
    int64_t zeros = 0;
    for (size_t n = 0; n < blocks.size(); ++n) {
      Block& b = blocks[n];
      size_t N = size_t(b.n[0]) * b.n[1] * b.n[2];
      for (auto& c : b.c) { c.resize(N); if (std::fread(c.data(), 8, N, f) != N) return stop("read error"); }
      for (size_t m = 0; m < N; ++m) {
        V p = b.p(m);
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
          nan.fail({int(n), int(m % b.n[0]), int(m / b.n[0] % b.n[1]), int(m / b.n[0] / b.n[1]), 0, p, ""});
        zeros += (p.x == 0 && std::signbit(p.x)) || (p.y == 0 && std::signbit(p.y)) || (p.z == 0 && std::signbit(p.z));
      }
    }
    std::fclose(f);
    add("file_size", PASS, msg);
    add("finite", ok(nan.bad == 0), str(nan.bad) + " points with NaN or infinity" + (nan.bad ? text(nan.list[0]) : ""), violations(nan));
    if (zeros) warnings.push_back(str(zeros) + " points hold a negative zero");
    return nan.bad == 0;
  }

  bool read_map() {
    std::ifstream f(dir + "/grid.nmf");
    std::vector<std::string> err;
    auto bad = [&](int line, const std::string& s) { if (err.size() < 20) err.push_back("line " + str(line) + ": " + s); };
    if (!f) err.push_back("cannot open grid.nmf");
    std::string s;
    int line = 0, stage = 0; size_t seen = 0;
    while (std::getline(f, s)) {
      ++line;
      std::istringstream in(s.substr(0, s.find('#')));
      std::vector<std::string> t;
      for (std::string w; in >> w;) t.push_back(w);
      if (t.empty()) continue;
      std::vector<int> v;
      bool whole = true;
      for (size_t m = stage == 2; m < t.size() && !(stage == 2 && m == 13); ++m) {
        char* e; long q = std::strtol(t[m].c_str(), &e, 10);
        if (*e || q < 0 || q > INT32_MAX) { whole = false; break; }
        v.push_back(int(q));
      }
      if (!whole) { bad(line, "not a whole number"); continue; }
      if (stage == 0) {
        if (v.size() != 1 || size_t(v[0]) != blocks.size()) { bad(line, "number of blocks differs from grid.x"); break; }
        stage = 1;
      } else if (stage == 1) {
        if (v.size() != 4 || size_t(v[0]) != seen + 1) bad(line, "expected: block idim jdim kdim");
        else for (int m = 0; m < 3; ++m) if (v[m + 1] != blocks[seen].n[m]) { bad(line, "block size differs from grid.x"); break; }
        if (++seen == blocks.size()) stage = 2;
      } else {
        Patch p; p.type = t[0]; p.line = line;
        bool join = p.type == "ONE_TO_ONE";
        if (std::find(std::begin(kTypes), std::end(kTypes), p.type) == std::end(kTypes)) { bad(line, "unknown type " + p.type); continue; }
        if (t.size() != (join ? 14u : 7u)) { bad(line, "wrong number of entries"); continue; }
        if (join && t[13] != "TRUE" && t[13] != "FALSE") { bad(line, "Swap must be TRUE or FALSE"); continue; }
        p.swap = join && t[13] == "TRUE";
        bool fine = true;
        for (int q = 0; q < (join ? 2 : 1) && fine; ++q) {
          Side& d = q ? p.b : p.a;
          const int* w = &v[6 * q];
          if (w[0] < 1 || size_t(w[0]) > blocks.size() || w[1] < 1 || w[1] > 6) { bad(line, "no such block or face"); fine = false; break; }
          d.b = w[0] - 1; d.f = w[1];
          std::copy(w + 2, w + 6, d.r);
          int np = blocks[d.b].n[kPrim[d.f]], ns = blocks[d.b].n[kSec[d.f]];
          for (int m = 0; m < 4; ++m) if (d.r[m] < 1 || d.r[m] > (m < 2 ? np : ns)) { bad(line, "range outside the face"); fine = false; break; }
          if (fine && (d.r[0] == d.r[1] || d.r[2] == d.r[3])) { bad(line, "range without any cell"); fine = false; }
        }
        if (fine) patches.push_back(p);
      }
    }
    if (stage != 2 && err.empty()) err.push_back("file ends before the block list is complete");
    std::string d = str(int64_t(patches.size())) + " patches";
    for (auto& e : err) d += "; " + e;
    add("map_file", ok(err.empty()), d);
    return err.empty();
  }

  // Very small reader for the values of gen.json; folder names serve when it is missing.
  void read_gen() {
    std::ifstream f(dir + "/gen.json");
    std::string s((std::istreambuf_iterator<char>(f)), {});
    char full[PATH_MAX];
    std::string d = realpath(dir.c_str(), full) ? full : dir;
    size_t c = d.rfind('/');
    level = d.substr(c == d.npos ? 0 : c + 1);
    if (c != d.npos && c > 0) { d.resize(c); c = d.rfind('/'); case_name = d.substr(c == d.npos ? 0 : c + 1); }
    if (s.empty()) {
      std::ifstream g(dir + "/grid.json");
      s.assign((std::istreambuf_iterator<char>(g)), {});
      if (!s.empty() && s.find("\"checked_by\"") == s.npos) {
        out_name = "check.json";
        warnings.push_back("grid.json comes from another tool and is kept; results are in check.json");
      } else if (s.empty()) {
        warnings.push_back("no gen.json: wall names and first-cell target unknown");
        return;
      }
    }
    auto after = [&](const char* key) { size_t q = s.find("\"" + std::string(key) + "\""); return q == s.npos ? q : s.find(':', q); };
    auto next = [&](size_t& q) {  // next quoted text from q on; q moves behind it
      size_t a = s.find('"', q), e = a == s.npos ? a : s.find('"', a + 1);
      q = e == s.npos ? e : e + 1;
      return e == s.npos ? std::string() : s.substr(a + 1, e - a - 1);
    };
    size_t q;
    if ((q = after("case")) != s.npos) case_name = next(q);
    if ((q = after("level")) != s.npos) level = next(q);
    if ((q = after("first_cell_target")) != s.npos) target = std::strtod(s.c_str() + q + 1, nullptr);
    if ((q = after("wall_names")) != s.npos)
      for (size_t e = s.find(']', q); q != s.npos && e != s.npos && s.find('"', q) < e;) wall_names.push_back(next(q));
  }

  // Optional exceptions.txt, one line each: block imin imax jmin jmax kmin kmax reason (cell numbers from 1).
  // Only the two angle checks can be excused this way: PLAN.md 6.5 allows listed exceptions for angles alone.
  void read_exceptions() {
    std::ifstream f(dir + "/exceptions.txt");
    for (std::string s; std::getline(f, s);) {
      s = s.substr(0, s.find('#'));
      if (s.find_first_not_of(" \t\r") == s.npos) continue;
      std::istringstream in(s);
      Exempt e{};
      in >> e.b; for (int& q : e.r) in >> q;
      std::getline(in >> std::ws, e.reason);
      if (e.reason.empty()) warnings.push_back("exceptions.txt: line ignored (needs 7 numbers and a reason): " + s);
      else exempt.push_back(e);
    }
  }

  void check_cover() {
    int64_t missing = 0, twice = 0;
    std::string where;
    for (size_t b = 0; b < blocks.size(); ++b)
      for (int f = 1; f <= 6; ++f) {
        int np = blocks[b].n[kPrim[f]] - 1, ns = blocks[b].n[kSec[f]] - 1;
        std::vector<uint16_t> c(size_t(np) * ns, 0);
        auto mark = [&](const Side& s) {
          if (size_t(s.b) != b || s.f != f) return;
          for (int q = std::min(s.r[2], s.r[3]) - 1; q < std::max(s.r[2], s.r[3]) - 1; ++q)
            for (int p = std::min(s.r[0], s.r[1]) - 1; p < std::max(s.r[0], s.r[1]) - 1; ++p) ++c[p + size_t(np) * q];
        };
        for (auto& p : patches) { mark(p.a); if (p.type == "ONE_TO_ONE") mark(p.b); }
        bool told = false;
        for (size_t m = 0; m < c.size(); ++m) {
          if (c[m] == 1) continue;
          ++(c[m] ? twice : missing);
          if (!told && where.size() < 600) {
            where += "; block " + str(b + 1) + " " + kFaceName[f] + " primary " + str(m % np + 1) + " secondary " + str(m / np + 1) +
                     (c[m] ? " covered " + str(c[m]) + " times" : " not covered");
            told = true;
          }
        }
      }
    add("faces_covered_once", ok(!missing && !twice), str(missing) + " cell faces uncovered, " + str(twice) + " covered more than once" + where);
  }

  // Point (p, q) of a side, counted from the first point of each range; layer 0 is on the face.
  static void side_point(const Block& b, const Side& s, int p, int q, int layer, int* out) {
    int a = kAxis[s.f];
    out[a] = is_max(s.f) ? b.n[a] - 1 - layer : layer;
    out[kPrim[s.f]] = s.r[0] - 1 + (s.r[1] > s.r[0] ? p : -p);
    out[kSec[s.f]] = s.r[2] - 1 + (s.r[3] > s.r[2] ? q : -q);
  }
  // Area vector, pointing out of a right-handed block, of the cell face between points (p, q) and (p+1, q+1) of the side.
  static V outward(const Block& b, const Side& s, int p, int q) {
    int c[4][3];
    side_point(b, s, p, q, 0, c[0]); side_point(b, s, p + 1, q, 0, c[1]);
    side_point(b, s, p + 1, q + 1, 0, c[2]); side_point(b, s, p, q + 1, 0, c[3]);
    V n = cross(b.p(c[2]) - b.p(c[0]), b.p(c[3]) - b.p(c[1]));  // twice the area, along primary x secondary
    double sg = (is_max(s.f) ? 1 : -1) * ((s.r[1] > s.r[0]) == (s.r[3] > s.r[2]) ? 1 : -1);
    return (0.5 * sg) * n;
  }

  void check_joins() {
    int64_t sizes = 0, joins = 0, points = 0;
    std::string where;
    Track diff(-1), turn(-1);
    for (auto& p : patches) {
      if (p.type != "ONE_TO_ONE") continue;
      ++joins;
      int a0 = std::abs(p.a.r[1] - p.a.r[0]), a1 = std::abs(p.a.r[3] - p.a.r[2]);
      int b0 = std::abs(p.b.r[1] - p.b.r[0]), b1 = std::abs(p.b.r[3] - p.b.r[2]);
      if (p.swap) std::swap(b0, b1);
      if (a0 != b0 || a1 != b1) {
        ++sizes;
        where += "; line " + str(p.line) + ": " + str(a0) + "x" + str(a1) + " cells against " + str(b0) + "x" + str(b1);
        continue;
      }
      const Block &A = blocks[p.a.b], &B = blocks[p.b.b];
      for (int s = 0; s <= a1; ++s)
        for (int r = 0; r <= a0; ++r) {
          int q[3], w[3];
          side_point(A, p.a, r, s, 0, q);
          side_point(B, p.b, p.swap ? s : r, p.swap ? r : s, 0, w);
          V u = A.p(q), v = B.p(w);
          ++points;
          auto loc = [&](double val) {
            return Loc{p.a.b, q[0], q[1], q[2], val, u, "map line " + str(p.line) + ", other side block " + str(p.b.b + 1) + " (" +
                       str(w[0] + 1) + "," + str(w[1] + 1) + "," + str(w[2] + 1) + ")"};
          };
          if (std::memcmp(&u, &v, sizeof(V))) { Loc l = loc(norm(u - v)); diff.see(l); diff.fail(l); }
          if (r < a0 && s < a1) {
            V n = outward(A, p.a, r, s), m = outward(B, p.b, p.swap ? s : r, p.swap ? r : s);
            double d = dot(n, m);  // the two cells must lie on opposite sides
            if (d > 0) { Loc l = loc(d / (norm(n) * norm(m))); turn.see(l); turn.fail(l); }
          }
        }
    }
    add("join_sizes_equal", ok(!sizes), str(joins) + " joins" + where);
    std::string d = str(diff.bad) + " of " + str(points) + " joint points differ";
    if (diff.bad) d += ", largest distance " + num(diff.worst.v) + text(diff.worst) + ", " + diff.worst.note;
    add("joins_bit_identical", ok(!diff.bad && !sizes), d, violations(diff));
    add("joins_opposite_sides", ok(!turn.bad && !sizes),
        str(turn.bad) + " joint faces with both cells on the same side" + (turn.bad ? text(turn.worst) + ", " + turn.worst.note : ""), violations(turn));
  }

  void check_planes() {
    double worst = 0; int n = 0; std::string d;
    for (auto& p : patches) {
      if (p.type != "Symmetry-Y") continue;
      ++n;
      const Block& b = blocks[p.a.b];
      double lo = kInf, hi = -kInf;
      for (int s = 0; s <= std::abs(p.a.r[3] - p.a.r[2]); ++s)
        for (int r = 0; r <= std::abs(p.a.r[1] - p.a.r[0]); ++r) {
          int q[3]; side_point(b, p.a, r, s, 0, q);
          double y = b.p(q).y; lo = std::min(lo, y); hi = std::max(hi, y);
        }
      if (hi - lo > kPlaneTol) d += "; line " + str(p.line) + " spans y " + num(lo) + " to " + num(hi);
      worst = std::max(worst, hi - lo);
    }
    if (!n) add("symmetry_plane", NA, "no Symmetry-Y patches");
    else add("symmetry_plane", ok(worst <= kPlaneTol), "largest spread in y " + num(worst) + " over " + str(n) + " patches" + d);
    if (worst > 0 && worst <= kPlaneTol) warnings.push_back("Symmetry-Y points differ in y by round-off (" + num(worst) + ")");

    if (!two_d) { add("two_d_unit_thickness", NA, "3-D grid"); return; }
    Track t(-1);
    for (size_t b = 0; b < blocks.size(); ++b) {
      double y0 = blocks[b].c[1][0] == 0 ? 0 : 1;  // k may run along +y or -y, the same way in the whole block
      for (int j = 0; j < blocks[b].n[1]; ++j)
        for (int i = 0; i < blocks[b].n[0]; ++i) {
          V u = blocks[b].p(blocks[b].pid(i, j, 0)), v = blocks[b].p(blocks[b].pid(i, j, 1));
          double e = std::max({std::abs(u.y - y0), std::abs(v.y - (1 - y0)), std::abs(u.x - v.x), std::abs(u.z - v.z)});
          if (e != 0) { Loc l{int(b), i, j, 0, e, u, ""}; t.see(l); t.fail(l); }
        }
    }
    add("two_d_unit_thickness", ok(!t.bad), str(t.bad) + " lines across the cell not exactly between y=0 and y=1 with equal x and z" + text(t.worst), violations(t));
  }

  void mark_near() {
    for (auto& b : blocks) b.near.assign(size_t(b.cells()), 0);
    for (auto& p : patches) {
      if (p.type != "WALL") continue;
      Block& b = blocks[p.a.b];
      int a = kAxis[p.a.f], u = kPrim[p.a.f], w = kSec[p.a.f], n = b.n[a] - 1, m = (n + 2) / 3, lo[3], hi[3];
      lo[a] = is_max(p.a.f) ? n - m : 0; hi[a] = is_max(p.a.f) ? n : m;
      lo[u] = std::min(p.a.r[0], p.a.r[1]) - 1; hi[u] = std::max(p.a.r[0], p.a.r[1]) - 1;
      lo[w] = std::min(p.a.r[2], p.a.r[3]) - 1; hi[w] = std::max(p.a.r[2], p.a.r[3]) - 1;
      for (int k = lo[2]; k < hi[2]; ++k)
        for (int j = lo[1]; j < hi[1]; ++j)
          for (int i = lo[0]; i < hi[0]; ++i) b.near[b.cid(i, j, k)] = 1;
    }
  }

  bool on_pole(int b, int i, int j, int k) const {
    int q[3] = {i, j, k};
    for (auto& p : patches) {
      if (p.type.compare(0, 4, "POLE") || p.a.b != b) continue;
      int a = kAxis[p.a.f], u = kPrim[p.a.f], w = kSec[p.a.f];
      if (q[a] != (is_max(p.a.f) ? blocks[b].n[a] - 2 : 0)) continue;
      auto in = [](int c, int r0, int r1) { return c + 1 >= std::min(r0, r1) && c + 1 < std::max(r0, r1); };
      if (in(q[u], p.a.r[0], p.a.r[1]) && in(q[w], p.a.r[2], p.a.r[3])) return true;
    }
    return false;
  }

  struct Cells {
    Track hex, corner, split, near, other, flat;
    double min_in = 90, max_in = 90;  // corner angles without folding
    int64_t negative = 0;
    double total = 0;
    int64_t hist[2][18] = {};
    void merge(const Cells& o) {
      hex.merge(o.hex); corner.merge(o.corner); split.merge(o.split); near.merge(o.near); other.merge(o.other); flat.merge(o.flat);
      min_in = std::min(min_in, o.min_in); max_in = std::max(max_in, o.max_in); negative += o.negative; total += o.total;
      for (int a = 0; a < 2; ++a) for (int m = 0; m < 18; ++m) hist[a][m] += o.hist[a][m];
    }
  };

  void one_cell(int nb, int i, int j, int k, Cells& r) const {
    const Block& b = blocks[nb];
    V p[8], o = b.p(b.pid(i, j, k));
    for (int m = 0; m < 8; ++m) p[m] = b.p(b.pid(i + (m & 1), j + ((m >> 1) & 1), k + (m >> 2))) - o;  // local origin keeps digits
    auto see = [&](Track& t, double v) { if (t.worst.b < 0 || v < t.worst.v) t.see({nb, i, j, k, v, b.centre(i, j, k), ""}); };
    auto fail = [&](Track& t, double v) { t.fail({nb, i, j, k, v, b.centre(i, j, k), ""}); };
    static const int flip[8] = {1, -1, -1, 1, -1, 1, 1, -1};  // (-1)^(number of set bits)
    double s_low = 1, s_high = 1, corner = kInf, flat2 = 1;
    bool zero_edge = false;
    for (int c = 0; c < 8; ++c) {
      V e[3] = {p[c ^ 1] - p[c], p[c ^ 2] - p[c], p[c ^ 4] - p[c]};
      double l[3] = {dot(e[0], e[0]), dot(e[1], e[1]), dot(e[2], e[2])};
      if (l[0] == 0 || l[1] == 0 || l[2] == 0) zero_edge = true;
      V x[3] = {cross(e[1], e[2]), cross(e[2], e[0]), cross(e[0], e[1])};
      double d = dot(e[0], x[0]);
      corner = std::min(corner, flip[c] * d / 6);
      for (int m = 0; m < 3; ++m) {
        int u = (m + 1) % 3, w = (m + 2) % 3;
        double q = l[u] * l[w];
        if (q == 0) continue;
        double x2 = dot(x[m], x[m]), s = x2 / q;  // sine squared from the cross product: accurate for very small angles
        double& low = dot(e[u], e[w]) >= 0 ? s_low : s_high;
        low = std::min(low, s);
        if (x2 > 0 && l[m] > 0) flat2 = std::min(flat2, d * d / (x2 * l[m]));
      }
    }
    // Four splits into six tetrahedra around a main diagonal.
    static const int perm[6][2] = {{0, 1}, {1, 2}, {2, 0}, {0, 2}, {2, 1}, {1, 0}};
    double sum = 0, best = -kInf;
    for (int c : {0, 1, 2, 4}) {
      double least = kInf;
      V diag = p[c ^ 7] - p[c];
      for (int m = 0; m < 6; ++m) {
        int a = c ^ (1 << perm[m][0]), d = a ^ (1 << perm[m][1]);
        double v = dot(p[a] - p[c], cross(p[d] - p[c], diag)) / 6 * flip[c] * (m < 3 ? 1 : -1);
        sum += v; least = std::min(least, v);
      }
      best = std::max(best, least);
    }
    double hex = sum / 4;
    r.total += hex;
    r.negative += hex < 0;
    see(r.hex, hex);
    if (!(hex > 0)) fail(r.hex, hex);
    bool pole = zero_edge && on_pole(nb, i, j, k);  // collapsed cells may have empty, but not negative, tetrahedra
    if (!pole) { see(r.corner, corner); see(r.split, best); }
    if (!(corner > 0) && !(pole && corner >= 0)) fail(r.corner, corner);
    if (!(best > 0) && !(pole && best >= 0)) fail(r.split, best);
    auto deg = [](double s2) { return std::asin(std::sqrt(std::min(1.0, s2))) * kDeg; };
    r.min_in = std::min(r.min_in, deg(s_low));
    r.max_in = std::max(r.max_in, 180 - deg(s_high));
    see(r.flat, deg(flat2));
    double ang = zero_edge && !pole ? 0 : deg(std::min(s_low, s_high));
    bool near = b.near[b.cid(i, j, k)];
    ++r.hist[near][std::min(17, int(ang / 5))];
    Track& t = near ? r.near : r.other;
    see(t, ang);
    if (ang < (near ? kAngleNear : kAngleElse) - kAngleTol) { if (excused(nb, i, j, k)) ++t.excused; else fail(t, ang); }
  }

  void check_cells() {
    Cells all;
    std::string left;
    unsigned nt = std::clamp(std::thread::hardware_concurrency(), 1u, 8u);
    for (size_t nb = 0; nb < blocks.size(); ++nb) {
      const Block& b = blocks[nb];
      int64_t rows = int64_t(b.n[1] - 1) * (b.n[2] - 1);
      std::vector<Cells> part(nt);
      std::vector<std::thread> pool;
      for (unsigned t = 0; t < nt; ++t)
        pool.emplace_back([&, t] {
          Cells r;
          for (int64_t q = rows * t / nt; q < rows * (t + 1) / nt; ++q)
            for (int i = 0; i < b.n[0] - 1; ++i) one_cell(int(nb), i, int(q % (b.n[1] - 1)), int(q / (b.n[1] - 1)), r);
          part[t] = std::move(r);
        });
      for (auto& t : pool) t.join();
      Cells sum;
      for (auto& q : part) sum.merge(q);
      if (sum.total <= 0 || sum.negative * 2 > b.cells()) left += (left.empty() ? "" : ", ") + str(nb + 1);
      all.merge(sum);
    }
    auto vol = [&](const char* name, const Track& t, const std::string& what) {
      add(name, ok(!t.bad), str(t.bad) + " cells with " + what + ", smallest " + num(t.worst.v) + text(t.worst), violations(t));
    };
    add("right_handed", ok(left.empty()), left.empty() ? "all blocks" : "left-handed or mostly negative blocks: " + left);
    vol("volume_hexahedron", all.hex, "volume <= 0");
    vol("volume_corner_tetrahedra", all.corner, "a corner tetrahedron <= 0");
    vol("volume_split_tetrahedra", all.split, "no all-positive split into 6 tetrahedra");
    auto angle = [&](const char* name, const Track& t, double lim) {
      if (t.worst.b < 0) { add(name, NA, "no such cells"); return; }
      add(name, ok(!t.bad), "smallest " + num(t.worst.v) + " deg (limit " + num(lim) + ")" + text(t.worst) + "; " + str(t.bad) + " cells below, " +
          str(t.excused) + " excused", violations(t));
    };
    angle("angle_near_wall", all.near, kAngleNear);
    angle("angle_elsewhere", all.other, kAngleElse);
    info += ",\n  \"smallest_interior_angle_deg\": " + num(all.min_in) + ", \"largest_interior_angle_deg\": " + num(all.max_in) +
            ",\n  \"smallest_line_to_face_angle\": " + json(all.flat.worst) + ",\n  \"total_volume\": " + num(all.total);
    for (int a = 0; a < 2; ++a) {
      info += std::string(",\n  \"angle_histogram_5deg_") + (a ? "near_wall" : "elsewhere") + "\": [";
      for (int m = 0; m < 18; ++m) info += (m ? ", " : "") + str(all.hist[a][m]);
      info += "]";
    }
  }

  void check_walls() {
    Track grow(-1), grow_all(-1);
    double lo_all = kInf, hi_all = -kInf;
    size_t w = 0;
    std::string js;
    for (auto& p : patches) {
      if (p.type != "WALL") continue;
      std::string name = w < wall_names.size() && !wall_names[w].empty() ? wall_names[w] : "wall" + str(w + 1);
      if (w < wall_names.size()) wall_names[w] = name;
      ++w;
      const Block& b = blocks[p.a.b];
      int a = kAxis[p.a.f], n = b.n[a] - 1, near = (n + 2) / 3;
      int np = std::abs(p.a.r[1] - p.a.r[0]), ns = std::abs(p.a.r[3] - p.a.r[2]);
      for (int s = 0; s <= ns; ++s)
        for (int r = 0; r <= np; ++r) {
          int q[3];
          side_point(b, p.a, r, s, 0, q);
          V prev = b.p(q);
          double last = 0;
          for (int m = 1; m <= n; ++m) {
            side_point(b, p.a, r, s, m, q);
            V here = b.p(q);
            double d = norm(here - prev);
            if (m > 1) {
              double g = d > 0 && last > 0 ? std::max(d / last, last / d) : 1e300;
              bool in = m <= near, over = in && g > kGrowth + kGrowthTol;
              if (over || g > grow_all.worst.v || (in && g > grow.worst.v)) {
                int c[3];  // the outer one of the two cells compared
                for (int e = 0; e < 3; ++e) c[e] = std::min(q[e], b.n[e] - 2);
                c[a] = is_max(p.a.f) ? n - m : m - 1;
                Loc l{p.a.b, c[0], c[1], c[2], g, prev, ""};
                grow_all.see(l);
                if (in) grow.see(l);
                if (over) grow.fail(l);
              }
            }
            last = d; prev = here;
          }
        }
      Track low(1), high(-1);
      double sum = 0;
      for (int s = 0; s < ns; ++s)
        for (int r = 0; r < np; ++r) {
          V nrm = outward(b, p.a, r, s), x{0, 0, 0};
          double len = norm(nrm), h = 0;
          int q[3], c[3] = {INT32_MAX, INT32_MAX, INT32_MAX};
          for (int m = 0; m < 4; ++m) {
            side_point(b, p.a, r + (m & 1), s + (m >> 1), 0, q);
            V u = b.p(q);
            for (int e = 0; e < 3; ++e) c[e] = std::min(c[e], q[e]);
            side_point(b, p.a, r + (m & 1), s + (m >> 1), 1, q);
            h -= dot(b.p(q) - u, nrm) / 4;
            x = x + 0.25 * u;
          }
          h = len > 0 ? h / len : 0;
          if (is_max(p.a.f)) --c[a];
          Loc l{p.a.b, c[0], c[1], c[2], h, x, ""};
          low.see(l); high.see(l); sum += h;
        }
      lo_all = std::min(lo_all, low.worst.v); hi_all = std::max(hi_all, high.worst.v);
      js += std::string(w > 1 ? "," : "") + "\n    {\"name\": " + quote(name) + ", \"map_line\": " + str(p.line) + ", \"mean\": " +
            num(sum / (double(np) * ns)) + ", \"min\": " + json(low.worst) + ", \"max\": " + json(high.worst) + "}";
      std::printf("first cell on %s: min %.4g%s\n              max %.4g%s\n", name.c_str(), low.worst.v, text(low.worst).c_str(),
                  high.worst.v, text(high.worst).c_str());
    }
    if (!w) { add("growth_near_wall", NA, "no WALL patches"); warnings.push_back("no WALL patches"); }
    else if (grow.worst.b < 0) add("growth_near_wall", NA, "too few layers to measure growth");
    else add("growth_near_wall", ok(!grow.bad), "largest " + num(grow.worst.v) + " (limit " + num(kGrowth) + ")" + text(grow.worst) + "; " +
             str(grow.bad) + " places above; over all layers " + num(grow_all.worst.v) + text(grow_all.worst), violations(grow));
    if (w != wall_names.size() && !wall_names.empty())
      warnings.push_back("gen.json names " + str(wall_names.size()) + " walls, the map file has " + str(w));
    for (size_t m = wall_names.size(); m < w; ++m) wall_names.push_back("wall" + str(m + 1));
    wall_names.resize(w);
    if (w && target > 0 && (lo_all < 0.9 * target || hi_all > 1.1 * target))
      warnings.push_back("first-cell height " + num(lo_all) + " to " + num(hi_all) + " is more than 10% from the target " + num(target));
    info += ",\n  \"first_cell_height\": " + num(lo_all) + ", \"first_cell_height_max\": " + num(hi_all) + ", \"first_cell_target\": " +
            (target > 0 ? num(target) : "null") + ",\n  \"largest_growth_ratio\": " + (grow.worst.b < 0 ? "null" : num(grow.worst.v)) +
            ", \"largest_growth_ratio_all_layers\": " + json(grow_all.worst) + ",\n  \"walls\": [" + js + "]";
  }

  // Git is asked about the folder of this program, because the grid may lie outside the project.
  static std::string git(const std::string& args) {
    char exe[4096]; uint32_t n = sizeof exe;
    if (_NSGetExecutablePath(exe, &n)) return "";
    std::string d(exe), q = "'", out;
    d.resize(d.rfind('/'));
    for (char c : d) { if (c == '\'') q += "'\\''"; else q += c; }
    if (FILE* p = popen(("git -C " + q + "' " + args + " 2>/dev/null").c_str(), "r")) {
      char s[256]; while (std::fgets(s, sizeof s, p)) out += s;
      pclose(p);
    }
    while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) out.pop_back();
    return out;
  }

  int run() {
    read_gen();
    read_exceptions();
    bool grid = read_grid(), map = !blocks.empty() && read_map();
    int64_t total = 0;
    for (auto& b : blocks) total += b.cells();
    two_d = !blocks.empty() && std::all_of(blocks.begin(), blocks.end(), [](auto& b) { return b.n[2] == 2; });
    if (!blocks.empty()) {
      if (two_d) add("cell_count", NA, str(total) + " cells, 2-D: no limit");
      const bool display = case_name == "crm_wbt_display";
      const int64_t most = display ? kMaxDisplay : kMaxCells;
      if (!two_d) add("cell_count", ok(total < most), str(total) + " cells (must be below " + str(most) + ")");
      if (!two_d && !display && total > kWarnCells) warnings.push_back("more than " + str(kWarnCells) + " cells");
      if (level == "fine")
        for (size_t b = 0; b < blocks.size(); ++b)
          for (int m = 0; m < (two_d ? 2 : 3); ++m)
            if ((blocks[b].n[m] - 1) % 6)
              warnings.push_back("block " + str(b + 1) + ": " + str(blocks[b].n[m] - 1) + " cells along " + "ijk"[m] + ", not divisible by 6");
    }
    if (map) check_cover();
    if (map && grid) { check_joins(); check_planes(); mark_near(); check_cells(); check_walls(); }
    else add("remaining_checks", NOT_RUN, "the files could not be read completely");
    bool pass = std::none_of(checks.begin(), checks.end(), [](auto& c) { return c.state == FAIL || c.state == NOT_RUN; });

    static const char* word[] = {"NOT RUN", "n/a", "FAIL", "pass"};
    static const char* result[] = {"not_run", "not_applicable", "fail", "pass"};
    for (auto& c : checks) std::printf("%-8s %-26s %s\n", word[c.state], c.name.c_str(), c.detail.c_str());
    for (auto& s : warnings) std::printf("warning  %s\n", s.c_str());
    auto list = [](size_t n, auto item) { std::string s = "["; for (size_t m = 0; m < n; ++m) s += (m ? ", " : "") + item(m); return s + "]"; };
    std::string commit = git("rev-parse HEAD");
    std::string js = "{\n  \"checked_by\": \"mesh/bin/check\",\n  \"case\": " + quote(case_name) + ", \"level\": " + quote(level) + ",\n  \"pass\": " + (pass ? "true" : "false") +
      ",\n  \"git_commit\": " + (commit.empty() ? "null" : quote(commit)) +
      ",\n  \"git_uncommitted_mesh_changes\": " + (git("status --porcelain -- ..").empty() ? "false" : "true") +
      ",\n  \"two_d\": " + (two_d ? "true" : "false") + ",\n  \"cells_total\": " + str(total) +
      ",\n  \"cells_per_block\": " + list(blocks.size(), [&](size_t b) { return str(blocks[b].cells()); }) +
      ",\n  \"block_points\": " + list(blocks.size(), [&](size_t b) { return "[" + str(blocks[b].n[0]) + ", " + str(blocks[b].n[1]) + ", " + str(blocks[b].n[2]) + "]"; }) +
      ",\n  \"wall_names\": " + list(wall_names.size(), [&](size_t m) { return quote(wall_names[m]); }) + info +
      ",\n  \"definitions\": {\"near_wall\": \"first third of the cell layers from a WALL face\", "
      "\"angle\": \"smallest corner angle between two grid lines, folded to 0..90 degrees\", "
      "\"tetrahedra\": \"8 corner tetrahedra, and at least one of the four 6-tetrahedra splits around a main diagonal\", "
      "\"growth\": \"neighbouring edge lengths along lines leaving the wall, larger over smaller\", "
      "\"first_cell_height\": \"normal to the wall, per wall cell; smallest value\", "
      "\"indices\": \"start at 1; cell i lies between points i and i+1\"},\n  \"checks\": {";
    for (size_t m = 0; m < checks.size(); ++m) {
      auto& c = checks[m];
      js += std::string(m ? "," : "") + "\n    " + quote(c.name) + ": {\"result\": \"" + result[c.state] + "\", \"detail\": " + quote(c.detail) +
            (c.extra.empty() ? "" : ", " + c.extra) + "}";
    }
    js += "\n  },\n  \"exceptions\": " + list(exempt.size(), [&](size_t m) {
      auto& e = exempt[m];
      std::printf("exception block %d cells i %d-%d, j %d-%d, k %d-%d: %s\n", e.b, e.r[0], e.r[1], e.r[2], e.r[3], e.r[4], e.r[5], e.reason.c_str());
      return "{\"block\": " + str(e.b) + ", \"cells\": " + list(6, [&](size_t q) { return str(e.r[q]); }) + ", \"reason\": " + quote(e.reason) + "}";
    }) + ",\n  \"warnings\": " + list(warnings.size(), [&](size_t m) { return quote(warnings[m]); }) + "\n}\n";
    std::ofstream f(dir + "/" + out_name);
    f << js; f.close();
    std::printf("%s  %s/%s, %lld cells in %zu block(s)\n", pass ? "GATE PASSED" : "GATE FAILED", case_name.c_str(), level.c_str(), (long long)total, blocks.size());
    if (!f) { std::fprintf(stderr, "cannot write %s/%s\n", dir.c_str(), out_name.c_str()); return 2; }
    return pass ? 0 : 1;
  }
};
}  // namespace

int main(int argc, char** argv) {
  struct stat st{};
  if (argc != 2 || stat(argv[1], &st) || !S_ISDIR(st.st_mode)) { std::fprintf(stderr, "usage: check <grid folder>\n"); return 2; }
  Checker c;
  c.dir = argv[1];
  return c.run();
}
