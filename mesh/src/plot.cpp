// Mesh figures as SVG: bin/plot <grid folder> <output folder> [options]
//   --view name=a0,a1,b0,b1   one more view of the 2-D mesh (x and z), or of the cut in 3-D (repeatable)
//   --every n                 draw every nth grid line everywhere (default: chosen per figure and written in it)
//   --layers n                layers shown in the wall figure (default 20)
//   --wall-at x               place of the wall figure, as a fraction of the wall's length in x (default 0.4)
//   --cut block,axis,index    3-D: cut at constant i, j or k, for example 1,k,40 (default: middle of the span)
//   --eye x,y,z               3-D: direction from which the surface is seen (default -1,0.9,1.1)
// 2-D: domain, near, leading_edge, trailing_edge, wall, blocks (if several), quality_angle, quality_growth.
// 3-D: surface, surface_tip, blocks, blocks_tip, symmetry_*, cut_*, wall, quality_*.
// Angle, growth and "near the wall" are defined as in check.cpp.
#include <sys/stat.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
struct V { double x = 0, y = 0, z = 0; };
V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V operator*(double s, V a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double norm(V a) { return std::sqrt(dot(a, a)); }
struct P2 { double a = 0, b = 0; };

struct Block {
  std::array<int, 3> n{};
  std::vector<double> c[3];
  V p(int i, int j, int k) const { size_t m = i + size_t(n[0]) * (j + size_t(n[1]) * k); return {c[0][m], c[1][m], c[2][m]}; }
  V p(const std::array<int, 3>& q) const { return p(q[0], q[1], q[2]); }
};
struct Side { int b, f, p0, p1, s0, s1; };  // points from 0, ranges increasing
struct Patch { std::string type; Side a, other; };
const int kAxis[7] = {-1, 2, 2, 0, 0, 1, 1}, kPrim[7] = {-1, 0, 0, 1, 1, 2, 2}, kSec[7] = {-1, 1, 1, 2, 2, 0, 0};
const int kMinFace[3] = {3, 5, 1};  // imin, jmin, kmin

struct Mesh { std::vector<Block> blocks; std::vector<Patch> patches; std::string name; bool two_d = false; };

Mesh read(const std::string& dir) {
  Mesh m;
  std::ifstream f(dir + "/grid.x", std::ios::binary);
  int32_t nb = 0;
  auto size = std::filesystem::file_size(dir + "/grid.x");
  if (!f.read(reinterpret_cast<char*>(&nb), 4) || nb < 1 || uint64_t(nb) * 12 > size) throw std::runtime_error("cannot read grid.x");
  m.blocks.resize(nb);
  double want = 4 + 12.0 * nb;
  for (auto& b : m.blocks) {
    f.read(reinterpret_cast<char*>(b.n.data()), 12);
    for (int d : b.n) if (!f || d < 2) throw std::runtime_error("bad block size in grid.x");
    want += 24.0 * b.n[0] * b.n[1] * b.n[2];
  }
  if (want != double(size)) throw std::runtime_error("grid.x has the wrong size; run bin/check");
  for (auto& b : m.blocks) for (auto& c : b.c) {
    c.resize(size_t(b.n[0]) * b.n[1] * b.n[2]);
    f.read(reinterpret_cast<char*>(c.data()), std::streamsize(c.size() * 8));
  }
  if (!f) throw std::runtime_error("cannot read grid.x");
  std::ifstream g(dir + "/grid.nmf");
  if (!g) throw std::runtime_error("cannot read grid.nmf");
  size_t skip = 1 + m.blocks.size();
  for (std::string s; std::getline(g, s);) {
    std::istringstream in(s.substr(0, s.find('#')));
    std::string t;
    if (!(in >> t)) continue;
    if (skip) { --skip; continue; }
    Patch p; p.type = t; p.other.b = -1;
    auto side = [&](Side& q) {
      int v[6]; for (int& e : v) if (!(in >> e)) throw std::runtime_error("bad line in grid.nmf: " + s);
      q = {v[0] - 1, v[1], std::min(v[2], v[3]) - 1, std::max(v[2], v[3]) - 1, std::min(v[4], v[5]) - 1, std::max(v[4], v[5]) - 1};
      if (q.b < 0 || size_t(q.b) >= m.blocks.size() || q.f < 1 || q.f > 6 || q.p0 < 0 || q.s0 < 0 || q.p1 >= m.blocks[q.b].n[kPrim[q.f]] || q.s1 >= m.blocks[q.b].n[kSec[q.f]])
        throw std::runtime_error("bad line in grid.nmf: " + s);
    };
    side(p.a);
    if (t == "ONE_TO_ONE") side(p.other);
    m.patches.push_back(p);
  }
  m.two_d = std::all_of(m.blocks.begin(), m.blocks.end(), [](auto& b) { return b.n[2] == 2; });
  auto full = std::filesystem::canonical(dir);
  m.name = full.parent_path().filename().string() + " " + full.filename().string();
  return m;
}
char patch_kind(const Mesh& m, int b, int f, int p, int s) {  // of a cell face: w wall, j joint, o other
  for (auto& q : m.patches)
    for (const Side* e : {&q.a, &q.other})
      if (e->b == b && e->f == f && p >= e->p0 && p < e->p1 && s >= e->s0 && s < e->s1) return q.type == "WALL" ? 'w' : q.type == "ONE_TO_ONE" ? 'j' : 'o';
  return 'o';
}

// ---- drawing -------------------------------------------------------------------------------------
const char *kInk = "#191919", *kGrey = "#666666", *kAxisCol = "#c2c2c2", *kGridCol = "#e7e7e7";
const char* kHue[8] = {"#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"};
const char* kRest = "#8a8a8a";  // blocks after the eighth, told apart by their printed number
const char* hue(int b) { return b < 8 ? kHue[b] : kRest; }

std::string fmt(const char* f, double v) { char s[64]; std::snprintf(s, sizeof s, f, v); return s; }
std::string number(double v) { return fmt("%.4g", v); }
std::string count(int64_t n) { std::string s = std::to_string(n); for (int q = int(s.size()) - 3; q > 0; q -= 3) s.insert(q, ","); return s; }

struct Frame {  // plot area in px, window in data units
  double L = 92, T = 100, W = 1060, H = 700, a0, a1, b0, b1;
  double X(double a) const { return L + (a - a0) / (a1 - a0) * W; }
  double Y(double b) const { return T + (b1 - b) / (b1 - b0) * H; }
  void fit() {  // give up unused width or height, within reason
    double s = std::max((a1 - a0) / W, (b1 - b0) / H);
    W = std::clamp((a1 - a0) / s, 600.0, W); H = std::clamp((b1 - b0) / s, 360.0, H);
  }
  void equal() {  // widen the window so that both axes have the same scale
    double s = std::max((a1 - a0) / W, (b1 - b0) / H), ca = 0.5 * (a0 + a1), cb = 0.5 * (b0 + b1);
    a0 = ca - 0.5 * s * W; a1 = ca + 0.5 * s * W; b0 = cb - 0.5 * s * H; b1 = cb + 0.5 * s * H;
  }
};

struct Svg {
  std::string s;
  double w, h;
  Svg(double W, double H) : w(W), h(H) {
    s = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" + number(w) + "\" height=\"" + number(h) + "\" viewBox=\"0 0 " + number(w) + " " + number(h) +
        "\" font-family=\"system-ui,-apple-system,'Segoe UI',sans-serif\" font-size=\"15\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n";
  }
  void text(double x, double y, const std::string& t, const char* anchor = "start", const char* fill = kGrey, double size = 15, const std::string& extra = "") {
    std::string e;
    for (char c : t) e += c == '&' ? "&amp;" : c == '<' ? "&lt;" : c == '>' ? "&gt;" : std::string(1, c);
    s += "<text x=\"" + fmt("%.1f", x) + "\" y=\"" + fmt("%.1f", y) + "\" text-anchor=\"" + anchor + "\" fill=\"" + fill + "\" font-size=\"" + number(size) + "\"" + extra + ">" + e + "</text>\n";
  }
  void line(double x0, double y0, double x1, double y1, const char* col, double width, const char* extra = "") {
    s += "<line x1=\"" + fmt("%.1f", x0) + "\" y1=\"" + fmt("%.1f", y0) + "\" x2=\"" + fmt("%.1f", x1) + "\" y2=\"" + fmt("%.1f", y1) + "\" stroke=\"" + col + "\" stroke-width=\"" + number(width) + "\"" + extra + "/>\n";
  }
  void title(const std::string& t, const std::string& sub) {
    text(24, 34, t, "start", kInk, 21, " font-weight=\"600\"");
    text(24, 58, sub, "start", kGrey, 15);
  }
  // Paths are drawn in tenths of a pixel to keep the numbers short.
  void path(const std::string& d, const char* col, double width, const char* extra = "") {
    if (!d.empty()) s += "<path transform=\"scale(.1)\" fill=\"none\" stroke=\"" + std::string(col) + "\" stroke-width=\"" + number(10 * width) + "\" stroke-linejoin=\"round\"" + extra + " d=\"" + d + "\"/>\n";
  }
  struct Key { const char* colour; double width; std::string label; };
  void legend(double y, const std::vector<Key>& keys) {
    double x = 24;
    for (auto& k : keys) { line(x, y - 5, x + 24, y - 5, k.colour, k.width); text(x + 31, y, k.label); x += 31 + 8.2 * double(k.label.size()) + 24; }
  }
  void save(const std::string& file) {
    std::ofstream f(file); f << s << "</svg>\n"; f.close();
    if (!f) throw std::runtime_error("cannot write " + file);
    std::printf("%s  %.0f kB\n", file.c_str(), double(s.size()) / 1000);
  }
};

double nice(double span, int n) {
  double r = span / n, e = std::pow(10, std::floor(std::log10(r))), m = r / e;
  return e * (m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10);
}
struct Axis { double unit = 1; std::string suffix; };
Axis unit_for(double span) {  // tiny windows are labelled in 10^-3, 10^-6
  if (span > 0.02) return {};
  if (span > 1e-3) return {1e-3, " (\xC3\x97" "10\xE2\x81\xBB\xC2\xB3)"};
  return {1e-6, " (\xC3\x97" "10\xE2\x81\xBB\xE2\x81\xB6)"};
}
void axes(Svg& g, const Frame& f, const std::string& ta, const std::string& tb, bool gridlines, bool tick_a = true) {
  for (int d = 0; d < 2; ++d) {
    double lo = d ? f.b0 : f.a0, hi = d ? f.b1 : f.a1;
    // Labels count from the axis origin, so 1.0005 needs its digits: only shrink the unit when all values are small.
    auto big = [](double p, double q) { return std::max(std::abs(p), std::abs(q)); };
    double size = big(lo, hi), both = std::max(big(f.a0, f.a1), big(f.b0, f.b1));
    if (std::abs((f.a1 - f.a0) / f.W / ((f.b1 - f.b0) / f.H) - 1) < 1e-6 && both < 0.05) size = both;  // equal scales: equal units
    Axis u = size < 0.05 ? unit_for(size) : Axis{};
    double st = nice((hi - lo) / u.unit, d ? 7 : 9);
    int dec = std::max(0, int(std::ceil(-std::log10(st) - 1e-9)));
    std::string F = "%." + std::to_string(dec) + "f";
    if (d || tick_a)
      for (double t = std::ceil(lo / u.unit / st - 1e-9) * st; t <= hi / u.unit * (1 + (hi > 0 ? 1e-9 : -1e-9)); t += st) {
        double v = std::abs(t) < 1e-9 * st ? 0 : t;
        if (d) { double y = f.Y(v * u.unit); if (gridlines) g.line(f.L, y, f.L + f.W, y, kGridCol, 1); else g.line(f.L - 5, y, f.L, y, kAxisCol, 1); g.text(f.L - 9, y + 5, fmt(F.c_str(), v), "end", kGrey, 14); }
        else { double x = f.X(v * u.unit); g.line(x, f.T + f.H, x, f.T + f.H + 5, kAxisCol, 1); g.text(x, f.T + f.H + 22, fmt(F.c_str(), v), "middle", kGrey, 14); }
      }
    if (d) { double y = f.T + f.H / 2; g.text(24, y, tb + u.suffix, "middle", kGrey, 15, " transform=\"rotate(-90 24 " + fmt("%.1f", y) + ")\""); }
    else g.text(f.L + f.W / 2, f.T + f.H + 48, ta + u.suffix, "middle");
  }
  if (gridlines) g.line(f.L, f.T + f.H, f.L + f.W, f.T + f.H, kAxisCol, 1);
  else g.s += "<rect x=\"" + number(f.L) + "\" y=\"" + number(f.T) + "\" width=\"" + number(f.W) + "\" height=\"" + number(f.H) + "\" fill=\"none\" stroke=\"" + kAxisCol + "\"/>\n";
}

// Clips a curve to the frame, drops points that do not bend it by 0.15 px, appends it to a path.
struct Pen {
  const Frame& f;
  std::string d;
  std::vector<std::array<double, 2>> run;
  explicit Pen(const Frame& fr) : f(fr) {}
  void flush() {
    if (run.size() > 1) {
      std::vector<char> keep(run.size(), 0);
      keep.front() = keep.back() = 1;
      std::vector<std::pair<size_t, size_t>> todo{{0, run.size() - 1}};
      while (!todo.empty()) {
        auto [a, b] = todo.back(); todo.pop_back();
        double dx = run[b][0] - run[a][0], dy = run[b][1] - run[a][1], l = std::hypot(dx, dy), far = 0; size_t at = 0;
        for (size_t m = a + 1; m < b; ++m) {
          double ex = run[m][0] - run[a][0], ey = run[m][1] - run[a][1];
          double t = l > 0 ? std::clamp((ex * dx + ey * dy) / (l * l), 0.0, 1.0) : 0, e = std::hypot(ex - t * dx, ey - t * dy);
          if (e > far) { far = e; at = m; }
        }
        if (far > 0.15) { keep[at] = 1; todo.push_back({a, at}); todo.push_back({at, b}); }
      }
      long px = 0, py = 0; bool first = true;
      for (size_t m = 0; m < run.size(); ++m) {
        if (!keep[m]) continue;
        long x = std::lround(10 * run[m][0]), y = std::lround(10 * run[m][1]);
        if (first) d += "M" + std::to_string(x) + " " + std::to_string(y) + "l";
        else if (x == px && y == py) continue;
        else { if (d.back() != 'l' && x >= px) d += ' '; d += std::to_string(x - px); if (y >= py) d += ' '; d += std::to_string(y - py); }
        first = false; px = x; py = y;
      }
      if (d.back() == 'l') d += "0 0";
    }
    run.clear();
  }
  void curve(size_t n, const std::function<P2(size_t)>& at) {
    std::array<double, 2> q{};
    for (size_t m = 0; m < n; ++m) {
      P2 p = at(m);
      std::array<double, 2> c{f.X(p.a), f.Y(p.b)};
      if (m) {
        double t0 = 0, t1 = 1, dx = c[0] - q[0], dy = c[1] - q[1];
        auto side = [&](double p1, double q1) {
          if (p1 == 0) { if (q1 < 0) t1 = -1; return; }
          double r = q1 / p1;
          if (p1 < 0) t0 = std::max(t0, r); else t1 = std::min(t1, r);
        };
        side(-dx, q[0] - f.L); side(dx, f.L + f.W - q[0]); side(-dy, q[1] - f.T); side(dy, f.T + f.H - q[1]);
        if (t0 > t1) flush();
        else {
          if (t0 > 0 || run.empty()) { flush(); run.push_back({q[0] + t0 * dx, q[1] + t0 * dy}); }
          run.push_back({q[0] + t1 * dx, q[1] + t1 * dy});
          if (t1 < 1) flush();
        }
      }
      q = c;
    }
    flush();
  }
};

// ---- index surfaces --------------------------------------------------------------------------------
struct Sheet {  // block surface at a constant index, or a part of it
  int b, axis, at, u, w, u0, u1, w0, w1;
  std::array<int, 3> q(int m, int n) const { std::array<int, 3> r{}; r[axis] = at; r[u] = m; r[w] = n; return r; }
};
Sheet sheet(const Mesh& m, int b, int axis, int at) {
  int u = (axis + 1) % 3, w = (axis + 2) % 3;
  return {b, axis, at, u, w, 0, m.blocks[b].n[u] - 1, 0, m.blocks[b].n[w] - 1};
}
Sheet sheet(const Mesh& m, const Side& s) {
  int a = kAxis[s.f], at = s.f % 2 ? 0 : m.blocks[s.b].n[a] - 1;
  return {s.b, a, at, kPrim[s.f], kSec[s.f], s.p0, s.p1, s.s0, s.s1};
}

struct Options {
  std::string grid, out;
  int every = 0, layers = 20;
  double wall_at = 0.4;
  V eye{-1, 0.9, 1.1};
  int cut[3] = {-1, 2, 0};
  std::vector<std::pair<std::string, std::array<double, 4>>> views;
};

struct Plotter {
  Mesh m;
  Options o;
  std::vector<Sheet> sheets;
  std::function<P2(V)> flat;
  std::string ta, tb;

  P2 at(const Sheet& s, int a, int b) const { return flat(m.blocks[s.b].p(s.q(a, b))); }
  // Walks the borders of the sheets: (kind, sheet, border curve over [m0, m1]).
  void borders(const std::function<void(char, const Sheet&, int, int, int)>& f) const {
    for (auto& s : sheets)
      for (int e = 0; e < 4; ++e) {
        int axis = e < 2 ? s.u : s.w, along = e < 2 ? s.w : s.u, end = e % 2 ? (e < 2 ? s.u1 : s.w1) : (e < 2 ? s.u0 : s.w0);
        int lo = e < 2 ? s.w0 : s.u0, hi = e < 2 ? s.w1 : s.u1;
        bool low = end == 0, high = end == m.blocks[s.b].n[axis] - 1;
        if (!low && !high) continue;
        int face = kMinFace[axis] + high;
        char last = 0; int from = lo;
        for (int q = lo; q <= hi; ++q) {
          char k = 0;
          if (q < hi) {
            int c[3]; c[along] = q; c[s.axis] = std::min(s.at, m.blocks[s.b].n[s.axis] - 2); c[axis] = 0;
            k = patch_kind(m, s.b, face, c[kPrim[face]], c[kSec[face]]);
          }
          if (k != last) { if (last) f(last, s, e, from, q); from = q; last = k; }
        }
      }
  }
  P2 border(const Sheet& s, int e, int q) const { return e == 0 ? at(s, s.u0, q) : e == 1 ? at(s, s.u1, q) : e == 2 ? at(s, q, s.w0) : at(s, q, s.w1); }

  static std::string lines_note(int n) { return n == 1 ? "every grid line drawn" : n == 2 ? "every 2nd grid line drawn" : n == 3 ? "every 3rd grid line drawn" : "every " + std::to_string(n) + "th grid line drawn"; }

  void draw(const std::string& file, const std::string& title, std::array<double, 4> win, bool by_block, int cap = 110) const {
    Frame f; f.a0 = win[0]; f.a1 = win[1]; f.b0 = win[2]; f.b1 = win[3]; f.fit(); f.equal();
    auto inside = [&](P2 p) { return p.a >= f.a0 && p.a <= f.a1 && p.b >= f.b0 && p.b <= f.b1; };
    // Lines in view, for each sheet and direction; the busiest direction decides.
    int most = 0;
    for (auto& s : sheets) {
      std::vector<char> U(s.u1 + 1, 0), W(s.w1 + 1, 0);
      for (int b = s.w0; b <= s.w1; ++b) for (int a = s.u0; a <= s.u1; ++a) if (inside(at(s, a, b))) U[a] = W[b] = 1;
      most = std::max({most, int(std::count(U.begin(), U.end(), 1)), int(std::count(W.begin(), W.end(), 1))});
    }
    int n = o.every;
    if (!n) for (int q : {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48}) { n = q; if (most <= cap * q) break; }
    for (;; n *= 2) {
      Svg g(std::max(900.0, f.L + f.W + 48), f.T + f.H + 70);
      std::vector<Svg::Key> keys;
      std::vector<std::pair<int, std::string>> net;  // colour index, path
      for (auto& s : sheets) {
        Pen pen(f);
        auto drawn = [&](int q, int lo, int hi) { return (q - lo) % n == 0 || q == hi; };
        for (int a = s.u0; a <= s.u1; ++a) if (drawn(a, s.u0, s.u1)) pen.curve(size_t(s.w1 - s.w0 + 1), [&](size_t q) { return at(s, a, s.w0 + int(q)); });
        for (int b = s.w0; b <= s.w1; ++b) if (drawn(b, s.w0, s.w1)) pen.curve(size_t(s.u1 - s.u0 + 1), [&](size_t q) { return at(s, s.u0 + int(q), b); });
        net.push_back({by_block ? s.b : 0, pen.d});
      }
      for (auto& [c, d] : net) g.path(d, hue(c), 0.6);
      if (by_block) {
        std::vector<int> seen;
        for (auto& e : net) if (!e.second.empty() && std::find(seen.begin(), seen.end(), e.first) == seen.end()) seen.push_back(e.first);
        std::sort(seen.begin(), seen.end());
        for (int b : seen) if (b < 8) keys.push_back({hue(b), 3, "block " + std::to_string(b + 1)});
        if (!seen.empty() && seen.back() >= 8) keys.push_back({kRest, 3, "further blocks, by number"});
      } else keys.push_back({hue(0), 1.5, "grid lines"});
      Pen wall(f), joint(f);
      borders([&](char k, const Sheet& s, int e, int q0, int q1) {
        if (k == 'o') return;
        (k == 'w' ? wall : joint).curve(size_t(q1 - q0 + 1), [&](size_t q) { return border(s, e, q0 + int(q)); });
      });
      if (!by_block && !joint.d.empty()) { g.path(joint.d, kHue[1], 2.2); keys.push_back({kHue[1], 2, "block join"}); }
      if (!wall.d.empty()) { g.path(wall.d, kInk, 1.8); keys.push_back({kInk, 2, "wall"}); }
      if (by_block)
        for (auto& s : sheets) {  // number at the visible point nearest to the middle of the visible part
          double sa = 0, sb = 0; int64_t c = 0;
          for (int b = s.w0; b <= s.w1; ++b) for (int a = s.u0; a <= s.u1; ++a) { P2 p = at(s, a, b); if (inside(p)) { sa += p.a; sb += p.b; ++c; } }
          if (!c) continue;
          P2 best; double d = 1e300;
          for (int b = s.w0; b <= s.w1; ++b) for (int a = s.u0; a <= s.u1; ++a) { P2 p = at(s, a, b); double e = std::hypot(p.a - sa / double(c), p.b - sb / double(c)); if (inside(p) && e < d) { d = e; best = p; } }
          double x = std::clamp(f.X(best.a), f.L + 20, f.L + f.W - 20), y = std::clamp(f.Y(best.b), f.T + 20, f.T + f.H - 20);
          g.s += "<circle cx=\"" + fmt("%.0f", x) + "\" cy=\"" + fmt("%.0f", y) + "\" r=\"13\" fill=\"#ffffff\"/>\n";
          g.text(x, y + 6, std::to_string(s.b + 1), "middle", kInk, 17, " font-weight=\"600\"");
        }
      if (g.s.size() > 900000 && n < 64) continue;
      g.title(title, m.name + ". " + char(std::toupper(lines_note(n)[0])) + lines_note(n).substr(1) + "; both axes to the same scale.");
      g.legend(86, keys);
      axes(g, f, ta, tb, false);
      g.save(o.out + "/" + file + ".svg");
      return;
    }
  }

  std::array<double, 4> all_window() const {
    std::array<double, 4> w{1e300, -1e300, 1e300, -1e300};
    for (auto& s : sheets) for (int b = s.w0; b <= s.w1; ++b) for (int a = s.u0; a <= s.u1; ++a) grow(w, at(s, a, b));
    double e = 0.03 * std::max(w[1] - w[0], w[3] - w[2]);
    return {w[0] - e, w[1] + e, w[2] - e, w[3] + e};
  }
  static void grow(std::array<double, 4>& w, P2 p) { w = {std::min(w[0], p.a), std::max(w[1], p.a), std::min(w[2], p.b), std::max(w[3], p.b)}; }

  void views(const std::string& pre, const std::string& what, bool edges) const {
    draw(pre + "domain", "Whole domain" + what, all_window(), false, 80);
    std::array<double, 4> w{1e300, -1e300, 1e300, -1e300};
    P2 le{1e300, 0}, te{-1e300, 0};
    borders([&](char k, const Sheet& s, int e, int q0, int q1) {
      if (k == 'w') for (int q = q0; q <= q1; ++q) { P2 p = border(s, e, q); grow(w, p); if (p.a < le.a) le = p; if (p.a > te.a) te = p; }
    });
    double c = w[1] - w[0], mid = 0.5 * (w[2] + w[3]);
    if (!(c > 0)) return;
    draw(pre + "near", "Around the wall" + what, {w[0] - 0.4 * c, w[1] + 0.6 * c, mid - 0.5 * c, mid + 0.5 * c}, false);
    if (!edges) return;
    draw(pre + "leading_edge", "Leading edge" + what, {le.a - 0.015 * c, le.a + 0.035 * c, le.b - 0.015 * c, le.b + 0.015 * c}, false);
    draw(pre + "trailing_edge", "Trailing edge" + what, {te.a - 0.02 * c, te.a + 0.03 * c, te.b - 0.015 * c, te.b + 0.015 * c}, false);
  }

  const Patch* main_wall() const {
    const Patch* best = nullptr; int64_t most = 0;
    for (auto& p : m.patches) if (p.type == "WALL") { int64_t n = int64_t(p.a.p1 - p.a.p0) * (p.a.s1 - p.a.s0); if (n > most) { most = n; best = &p; } }
    return best;
  }

  // Layers next to the wall, unrolled: distance along the wall against height above it.
  void wall_figure() const {
    const Patch* p = main_wall();
    if (!p) return;
    Sheet s = sheet(m, p->a);
    const Block& b = m.blocks[s.b];
    double yu = 0, yw = 0;  // the line follows the flow: the direction with less change in y
    { V o0 = b.p(s.q(s.u0, s.w0)), a = b.p(s.q(s.u1, s.w0)), c = b.p(s.q(s.u0, s.w1)); yu = std::abs(a.y - o0.y); yw = std::abs(c.y - o0.y); }
    bool along_u = yu < yw || (yu == yw && s.u1 - s.u0 > s.w1 - s.w0);
    int lo = along_u ? s.u0 : s.w0, hi = along_u ? s.u1 : s.w1, fix = m.two_d ? 0 : along_u ? (s.w0 + s.w1) / 2 : (s.u0 + s.u1) / 2;
    int top = b.n[s.axis] - 1, L = std::min(o.layers, top);
    auto pt = [&](int q, int layer) { auto c = along_u ? s.q(q, fix) : s.q(fix, q); c[s.axis] = s.at ? s.at - layer : layer; return b.p(c); };
    double x0 = 1e300, x1 = -1e300;
    for (int q = lo; q <= hi; ++q) { x0 = std::min(x0, pt(q, 0).x); x1 = std::max(x1, pt(q, 0).x); }
    double want = x0 + o.wall_at * (x1 - x0), best = 1e300; int mid = lo;
    for (int q = lo + 1; q < hi; ++q) { V v = pt(q, 0); double d = std::abs(v.x - want) - (v.z > pt((lo + hi) / 2, 0).z ? 0.05 * (x1 - x0) : 0); if (d < best) { best = d; mid = q; } }
    int c0 = std::max(lo, mid - 15), c1 = std::min(hi, mid + 15);
    std::vector<double> arc(c1 - c0 + 1, 0.0);
    for (int q = c0 + 1; q <= c1; ++q) arc[q - c0] = arc[q - c0 - 1] + norm(pt(q, 0) - pt(q - 1, 0));
    auto place = [&](int q, int layer) {
      V t = pt(std::min(q + 1, hi), 0) - pt(std::max(q - 1, lo), 0); t = (1 / norm(t)) * t;
      V d = pt(q, layer) - pt(q, 0);
      double s1 = dot(d, t);
      return P2{arc[q - c0] - arc[mid - c0] + s1, norm(d - s1 * t)};
    };
    Frame f; f.a0 = place(c0, 0).a; f.a1 = place(c1, 0).a; f.b0 = 0; f.b1 = 0;
    for (int q = c0; q <= c1; ++q) f.b1 = std::max(f.b1, place(q, L).b);
    f.b1 *= 1.03;
    if (!(f.a1 > f.a0) || !(f.b1 > 0)) return;
    Pen pen(f), wall(f);
    for (int q = c0; q <= c1; ++q) pen.curve(size_t(L + 1), [&](size_t l) { return place(q, int(l)); });
    for (int l = 1; l <= L; ++l) pen.curve(size_t(c1 - c0 + 1), [&](size_t q) { return place(c0 + int(q), l); });
    wall.curve(size_t(c1 - c0 + 1), [&](size_t q) { return place(c0 + int(q), 0); });
    Svg g(1200, 870);
    g.path(pen.d, hue(0), 0.8); g.path(wall.d, kInk, 3);
    V c = pt(mid, 0);
    g.title("First " + std::to_string(L) + " layers above the wall",
            m.name + ". Every grid line drawn; height is stretched " + number((f.W / (f.a1 - f.a0)) > 0 ? (f.H / (f.b1 - f.b0)) / (f.W / (f.a1 - f.a0)) : 0) +
            " times against length. Centre: x = " + number(c.x) + (m.two_d ? "" : ", y = " + number(c.y)) + ", z = " + number(c.z) + "; first layer " + fmt("%.3g", place(mid, 1).b) + " high.");
    g.legend(86, {{hue(0), 1.5, "grid lines"}, {kInk, 3, "wall"}});
    axes(g, f, "distance along the wall", "height above the wall", false);
    g.save(o.out + "/wall.svg");
  }

  // ---- 3-D surface ---------------------------------------------------------------------------------
  void surface(const std::string& file, const std::string& title, bool by_block, double y_from, bool with_symmetry) const {
    V e = (1 / norm(o.eye)) * o.eye, r = cross({0, 0, 1}, e);
    if (norm(r) < 1e-9) r = {1, 0, 0};
    r = (1 / norm(r)) * r;
    V up = cross(e, r);
    int64_t cells = 0;
    std::vector<std::pair<const Patch*, Sheet>> parts;
    for (auto& p : m.patches)
      if (p.type == "WALL" && !(y_from > -1e299 && !reaches(p.a, y_from))) parts.push_back({&p, sheet(m, p.a)});
    struct Quad { double depth; std::array<P2, 4> p; int fill; };
    for (auto& [p, s] : parts)
      for (int b = s.w0; b < s.w1; ++b) for (int a = s.u0; a < s.u1; ++a) if (m.blocks[s.b].p(s.q(a, b)).y >= y_from) ++cells;
    int n = o.every;
    if (!n) for (int q : {1, 2, 3, 4, 6, 8, 12, 16, 24}) { n = q; if (cells / (int64_t(q) * q) <= 14000) break; }
    std::vector<Quad> quads;
    std::array<double, 4> win{1e300, -1e300, 1e300, -1e300};
    for (auto& [p, s] : parts) {
      const Block& B = m.blocks[s.b];
      double out = p->a.f % 2 ? 1 : -1;  // primary x secondary points into the block on a min face
      for (int b = s.w0; b < s.w1; b += n) for (int a = s.u0; a < s.u1; a += n) {
        int a1 = std::min(a + n, s.u1), b1 = std::min(b + n, s.w1);
        V q[4] = {B.p(s.q(a, b)), B.p(s.q(a1, b)), B.p(s.q(a1, b1)), B.p(s.q(a, b1))};
        if (q[0].y < y_from) continue;
        V nrm = out * cross(q[2] - q[0], q[3] - q[1]);
        double l = norm(nrm), face = l > 0 ? dot(nrm, e) / l : 0;
        Quad t;
        t.depth = 0.25 * (dot(q[0], e) + dot(q[1], e) + dot(q[2], e) + dot(q[3], e));
        for (int c = 0; c < 4; ++c) { t.p[c] = {dot(q[c], r), dot(q[c], up)}; grow(win, t.p[c]); }
        t.fill = (by_block ? 4 * std::min(s.b, 8) : 0) + std::clamp(int(4 * face), 0, 3);
        if (face > 0) quads.push_back(t);
      }
    }
    if (quads.empty()) return;
    std::sort(quads.begin(), quads.end(), [](auto& a, auto& b) { return a.depth < b.depth; });
    Frame f; f.a0 = win[0]; f.a1 = win[1]; f.b0 = win[2]; f.b1 = win[3];
    double pad = 0.04 * (f.a1 - f.a0); f.a0 -= pad; f.a1 += pad; f.b0 -= pad; f.b1 += pad;
    f.L = 24; f.W = 1152; f.H = 660; f.equal();
    Svg g(1200, 870);
    std::vector<Svg::Key> keys;
    if (with_symmetry) {  // the plane behind the body, as thin lines in the block's colour
      for (auto& p : m.patches) {
        if (p.type != "Symmetry-Y") continue;
        Sheet s = sheet(m, p.a);
        Pen pen(f);
        int k = std::max({1, (s.u1 - s.u0) / 60, (s.w1 - s.w0) / 60});
        auto pt = [&](int a, int b) { V v = m.blocks[s.b].p(s.q(a, b)); return P2{dot(v, r), dot(v, up)}; };
        for (int a = s.u0; a <= s.u1; ++a) if ((a - s.u0) % k == 0 || a == s.u1) pen.curve(size_t(s.w1 - s.w0 + 1), [&](size_t q) { return pt(a, s.w0 + int(q)); });
        for (int b = s.w0; b <= s.w1; ++b) if ((b - s.w0) % k == 0 || b == s.w1) pen.curve(size_t(s.u1 - s.u0 + 1), [&](size_t q) { return pt(s.u0 + int(q), b); });
        g.path(pen.d, hue(s.b), 0.4, " opacity=\".45\"");
      }
    }
    static const double tint[4] = {0.55, 0.42, 0.30, 0.18};  // share of the hue in the fill; lighter faces the viewer
    auto mix = [&](int fill) {
      const char* h = by_block ? hue(fill / 4) : kRest; int c[3];
      std::sscanf(h, "#%2x%2x%2x", (unsigned*)&c[0], (unsigned*)&c[1], (unsigned*)&c[2]);
      char s[16]; double t = tint[fill % 4];
      std::snprintf(s, sizeof s, "#%02x%02x%02x", int(255 + t * (c[0] - 255)), int(255 + t * (c[1] - 255)), int(255 + t * (c[2] - 255)));
      return std::string(s);
    };
    g.s += "<g transform=\"scale(.1)\" stroke=\"" + std::string(by_block ? "#444444" : hue(0)) + "\" stroke-width=\"" + (by_block ? "3" : "5") + "\" stroke-linejoin=\"round\">\n";
    int last = -1;
    for (auto& q : quads) {
      long X[4], Y[4];
      for (int c = 0; c < 4; ++c) { X[c] = std::lround(10 * f.X(q.p[c].a)); Y[c] = std::lround(10 * f.Y(q.p[c].b)); }
      if (q.fill != last) { if (last >= 0) g.s += "</g>"; g.s += "<g fill=\"" + mix(q.fill) + "\">\n"; last = q.fill; }
      g.s += "<path d=\"M" + std::to_string(X[0]) + " " + std::to_string(Y[0]) + "l";
      for (int c = 1; c < 4; ++c) g.s += (c > 1 ? " " : "") + std::to_string(X[c] - X[c - 1]) + " " + std::to_string(Y[c] - Y[c - 1]);
      g.s += "z\"/>";
    }
    g.s += "</g></g>\n";
    if (by_block) {
      std::vector<char> used(m.blocks.size(), 0);
      for (auto& [p, s] : parts) used[s.b] = 1;
      if (with_symmetry) for (auto& p : m.patches) if (p.type == "Symmetry-Y") used[p.a.b] = 1;
      bool rest = false;
      for (size_t b = 0; b < used.size(); ++b) if (used[b]) { if (b < 8) keys.push_back({hue(int(b)), 8, "block " + std::to_string(b + 1)}); else rest = true; }
      if (rest) keys.push_back({kRest, 8, "further blocks"});
    }
    char seen[120]; std::snprintf(seen, sizeof seen, "seen from direction (%.3g, %.3g, %.3g)", o.eye.x, o.eye.y, o.eye.z);
    std::string note = lines_note(n); note[0] = char(std::toupper(note[0]));
    g.title(title, m.name + ". " + note + (with_symmetry ? " on the wall, fewer on the symmetry plane; " : "; ") + seen + ", no perspective.");
    if (!keys.empty()) g.legend(86, keys);
    // Scale bar and axis directions replace numbered axes in a projected view.
    double len = nice((f.a1 - f.a0) / 6, 1), px = len / (f.a1 - f.a0) * f.W;
    g.line(40, 838, 40 + px, 838, kInk, 2); g.text(40 + px / 2, 830, number(len) + " mesh units", "middle", kGrey, 14);
    V dir[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int d = 0; d < 3; ++d) {
      double dx = 42 * dot(dir[d], r), dy = -42 * dot(dir[d], up);
      g.line(1110, 828, 1110 + dx, 828 + dy, kInk, 1.5); g.text(1110 + 1.35 * dx, 833 + 1.35 * dy, std::string(1, "xyz"[d]), "middle", kInk, 15);
    }
    g.save(o.out + "/" + file + ".svg");
  }
  bool reaches(const Side& s, double y) const {
    Sheet q = sheet(m, s);
    for (int b = q.w0; b <= q.w1; ++b) for (int a = q.u0; a <= q.u1; ++a) if (m.blocks[q.b].p(q.q(a, b)).y >= y) return true;
    return false;
  }

  // ---- quality -------------------------------------------------------------------------------------
  void bars(Svg& g, const Frame& f, const std::vector<double>& share, double a0, double step) const {
    for (size_t q = 0; q < share.size(); ++q) {
      if (share[q] <= 0) continue;
      double x0 = f.X(a0 + step * double(q)) + 1, x1 = f.X(a0 + step * double(q + 1)) - 1, w = std::min(24.0, x1 - x0), x = 0.5 * (x0 + x1 - w);
      double y = std::min(f.Y(share[q]), f.T + f.H - 1.5), h = f.T + f.H - y, c = std::min(4.0, h);
      g.s += "<path fill=\"" + std::string(hue(0)) + "\" d=\"M" + fmt("%.1f", x) + " " + fmt("%.1f", f.T + f.H) + "v" + fmt("%.1f", -(h - c)) + "q0 " + fmt("%.1f", -c) + " " + fmt("%.1f", c) + " " + fmt("%.1f", -c) +
             "h" + fmt("%.1f", w - 2 * c) + "q" + fmt("%.1f", c) + " 0 " + fmt("%.1f", c) + " " + fmt("%.1f", c) + "v" + fmt("%.1f", h - c) + "z\"><title>" + fmt("%g", a0 + step * double(q)) + " to " +
             fmt("%g", a0 + step * double(q + 1)) + ": " + fmt("%.3g", share[q]) + "%</title></path>\n";
    }
  }
  void limit(Svg& g, const Frame& f, double v, const std::string& label, bool left) const {
    double x = f.X(v);
    g.line(x, f.T, x, f.T + f.H, kGrey, 1.5, " stroke-dasharray=\"6 4\"");
    g.text(x + (left ? -7 : 7), f.T + 14, label, left ? "end" : "start", kGrey, 14);
  }

  void quality() const {
    std::vector<double> ang[2] = {std::vector<double>(90, 0.0), std::vector<double>(90, 0.0)};
    double low[2] = {1e300, 1e300}; int64_t n[2] = {0, 0}, under[2] = {0, 0};
    std::vector<double> gr(31, 0.0); double top = 0; int64_t ng = 0, over = 0;
    for (size_t nb = 0; nb < m.blocks.size(); ++nb) {
      const Block& b = m.blocks[nb];
      int ci = b.n[0] - 1, cj = b.n[1] - 1, ck = b.n[2] - 1;
      std::vector<char> near(size_t(ci) * cj * ck, 0);
      for (auto& p : m.patches) {
        if (p.type != "WALL" || p.a.b != int(nb)) continue;
        int a = kAxis[p.a.f], N = b.n[a] - 1, L = (N + 2) / 3; bool high = p.a.f % 2 == 0;
        std::array<int, 3> q;
        for (int s = p.a.s0; s <= p.a.s1; ++s) for (int r = p.a.p0; r <= p.a.p1; ++r) {
          q[kPrim[p.a.f]] = r; q[kSec[p.a.f]] = s;
          double last = 0; V prev;
          for (int l = 0; l <= L; ++l) {
            q[a] = high ? N - l : l;
            V v = b.p(q);
            if (l) {
              double d = norm(v - prev);
              if (l > 1) { double t = std::max(d / last, last / d); top = std::max(top, t); over += t > 1.2 + 1e-6; ++ng; ++gr[size_t(std::clamp((t - 1) * 100 + 1e-6, 0.0, 30.0))]; }
              last = d;
            }
            prev = v;
            if (l < L && r < p.a.p1 && s < p.a.s1) { auto c = q; if (high) --c[a]; near[c[0] + size_t(ci) * (c[1] + size_t(cj) * c[2])] = 1; }
          }
        }
      }
      size_t id = 0;
      for (int k = 0; k < ck; ++k) for (int j = 0; j < cj; ++j) for (int i = 0; i < ci; ++i, ++id) {
        V p[8]; double s2 = 1;
        for (int c = 0; c < 8; ++c) p[c] = b.p(i + (c & 1), j + (c >> 1 & 1), k + (c >> 2));
        for (int c = 0; c < 8; ++c) {
          V e[3] = {p[c ^ 1] - p[c], p[c ^ 2] - p[c], p[c ^ 4] - p[c]};
          for (int d = 0; d < 3; ++d) { V u = e[d], w = e[(d + 1) % 3], x = cross(u, w); double q = dot(u, u) * dot(w, w); if (q > 0) s2 = std::min(s2, dot(x, x) / q); }
        }
        double t = std::asin(std::sqrt(s2)) * 180 / M_PI;
        int w = near[id];
        low[w] = std::min(low[w], t); ++n[w]; under[w] += t < (w ? 20 : 10) - 1e-6;
        ++ang[w][size_t(std::min(29, int((t + 1e-5) / 3)))];
      }
    }
    Svg g(1200, 870);
    g.title("Smallest angle in each cell", m.name + ". Angle between grid lines at the cell corners, 90 degrees is best. Share of the cells of each region, in bins of 3 degrees.");
    double top0 = 100;
    for (int w : {1, 0}) {
      if (!n[w]) continue;
      std::vector<double> share; double most = 0;
      for (int q = 0; q < 30; ++q) { share.push_back(100 * ang[w][q] / double(n[w])); most = std::max(most, share.back()); }
      Frame f; f.T = top0 + 28; f.H = 260; f.a0 = 0; f.a1 = 90; f.b0 = 0; f.b1 = most * 1.12;
      double lim = w ? 20 : 10;
      g.text(f.L, top0 + 12, std::string(w ? "Near the wall (first third of the layers)" : "Elsewhere") + ": " + count(n[w]) + " cells, smallest " + fmt("%.1f", low[w]) + " degrees, " + count(under[w]) + " below the limit", "start", kInk, 16);
      axes(g, f, w && n[0] ? "" : "smallest angle, degrees", "% of cells", true);
      bars(g, f, share, 0, 3);
      limit(g, f, lim, "limit " + number(lim), false);
      top0 += 360;
    }
    g.save(o.out + "/quality_angle.svg");
    if (!ng) return;
    Svg h(1200, 620);
    h.title("Growth from one layer to the next near the wall", m.name + ". First third of the layers; larger spacing divided by smaller. " + count(ng) + " ratios, largest " + fmt("%.3f", top) + ", " + count(over) + " above the limit.");
    std::vector<double> share; double most = 0;
    for (double q : gr) { share.push_back(100 * q / double(ng)); most = std::max(most, share.back()); }
    Frame f; f.H = 440; f.a0 = 1; f.a1 = 1.31; f.b0 = 0; f.b1 = most * 1.12;
    axes(h, f, "growth ratio (the last bar holds everything above 1.30)", "% of ratios", true);
    bars(h, f, share, 1, 0.01);
    limit(h, f, 1.2, "limit 1.2", false);
    h.save(o.out + "/quality_growth.svg");
  }

  void run() {
    std::filesystem::create_directories(o.out);
    flat = [](V v) { return P2{v.x, v.z}; }; ta = "x"; tb = "z";
    if (m.two_d) {
      for (size_t b = 0; b < m.blocks.size(); ++b) sheets.push_back(sheet(m, int(b), 2, 0));
      views("", "", true);
      for (auto& [name, w] : o.views) draw(name, "View " + name, w, false);
      if (m.blocks.size() > 1) draw("blocks", "Blocks", all_window(), true, 50);
    } else {
      surface("surface", "Mesh on the wall", false, -1e300, false);
      double y0 = 1e300, y1 = -1e300;
      for (auto& p : m.patches) if (p.type == "WALL") { Sheet s = sheet(m, p.a); for (int b = s.w0; b <= s.w1; ++b) for (int a = s.u0; a <= s.u1; ++a) { double y = m.blocks[s.b].p(s.q(a, b)).y; y0 = std::min(y0, y); y1 = std::max(y1, y); } }
      if (y1 > y0) surface("surface_tip", "Mesh on the wall, outer 8% of the span", false, y1 - 0.08 * (y1 - y0), false);
      surface("blocks", "Blocks", true, -1e300, true);
      if (m.blocks.size() > 1 && y1 > y0) surface("blocks_tip", "Blocks at the outer 8% of the span", true, y1 - 0.08 * (y1 - y0), false);
      for (auto& p : m.patches) if (p.type == "Symmetry-Y") {
        // Only the plane the body stands on: the smallest y.
        double y = m.blocks[p.a.b].p(sheet(m, p.a).q(p.a.p0, p.a.s0)).y;
        if (!sheets.empty()) { double have = m.blocks[sheets[0].b].p(sheets[0].q(sheets[0].u0, sheets[0].w0)).y; if (y > have + 1e-9) continue; if (y < have - 1e-9) sheets.clear(); }
        sheets.push_back(sheet(m, p.a));
      }
      if (!sheets.empty()) views("symmetry_", ", symmetry plane", true);
      sheets.clear();
      Sheet c{};
      if (o.cut[0] >= 0) c = sheet(m, o.cut[0], o.cut[1], o.cut[2]);
      else if (const Patch* p = main_wall()) {
        Sheet s = sheet(m, p->a); const Block& b = m.blocks[s.b];
        auto change = [&](int a0, int b0, int a1, int b1) { return std::abs(b.p(s.q(a1, b1)).y - b.p(s.q(a0, b0)).y); };
        int um = (s.u0 + s.u1) / 2, wm = (s.w0 + s.w1) / 2;
        bool u = change(s.u0, wm, s.u1, wm) > change(um, s.w0, um, s.w1);  // the spanwise direction; cut it at mid-span
        int lo = u ? s.u0 : s.w0, hi = u ? s.u1 : s.w1, at = lo; double best = 1e300;
        auto y = [&](int q) { return b.p(u ? s.q(q, wm) : s.q(um, q)).y; };
        for (int q = lo; q <= hi; ++q) { double d = std::abs(y(q) - 0.5 * (y(lo) + y(hi))); if (d < best) { best = d; at = q; } }
        c = sheet(m, s.b, u ? s.u : s.w, at);
      } else c = sheet(m, 0, 2, m.blocks[0].n[2] / 2);
      // Look along the direction in which the cut extends least.
      double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
      for (int b = c.w0; b <= c.w1; ++b) for (int a = c.u0; a <= c.u1; ++a) { V v = m.blocks[c.b].p(c.q(a, b)); double q[3] = {v.x, v.y, v.z}; for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], q[d]); hi[d] = std::max(hi[d], q[d]); } }
      int thin = 1; for (int d : {2, 0}) if (hi[d] - lo[d] < 0.999 * (hi[thin] - lo[thin])) thin = d;
      if (thin == 2) { flat = [](V v) { return P2{v.x, v.y}; }; ta = "x"; tb = "y"; }
      if (thin == 0) { flat = [](V v) { return P2{v.y, v.z}; }; ta = "y"; tb = "z"; }
      sheets = {c};
      std::string what = ", cut at " + std::string(1, "ijk"[c.axis]) + " = " + std::to_string(c.at + 1) + " of block " + std::to_string(c.b + 1) + (thin == 1 ? (number(lo[1]) == number(hi[1]) ? " (y = " + number(lo[1]) + ")" : " (y from " + number(lo[1]) + " to " + number(hi[1]) + ")") : "");
      views("cut_", what, false);
      for (auto& [name, w] : o.views) draw(name, "View " + name + what, w, false);
    }
    wall_figure();
    quality();
  }
};

[[noreturn]] void usage(const std::string& why) {
  std::fprintf(stderr, "%s\nusage: plot <grid folder> <output folder> [--view name=a0,a1,b0,b1] [--every n] [--layers n] [--wall-at x] [--cut block,axis,index] [--eye x,y,z]\n", why.c_str());
  std::exit(2);
}
std::vector<double> numbers(const std::string& s, size_t n) {
  std::vector<double> v; std::istringstream in(s);
  for (std::string t; std::getline(in, t, ',');) { char* e; v.push_back(std::strtod(t.c_str(), &e)); if (t.empty() || *e) usage("not a number: " + t); }
  if (v.size() != n) usage("expected " + std::to_string(n) + " numbers in " + s);
  return v;
}
}  // namespace

int main(int argc, char** argv) try {
  Plotter p;
  std::vector<std::string> pos;
  for (int a = 1; a < argc; ++a) {
    std::string s = argv[a];
    if (s.rfind("--", 0)) { pos.push_back(s); continue; }
    if (a + 1 >= argc) usage(s + " needs a value");
    std::string v = argv[++a];
    if (s == "--every") p.o.every = int(numbers(v, 1)[0]);
    else if (s == "--layers") p.o.layers = int(numbers(v, 1)[0]);
    else if (s == "--wall-at") p.o.wall_at = numbers(v, 1)[0];
    else if (s == "--eye") { auto q = numbers(v, 3); p.o.eye = {q[0], q[1], q[2]}; if (norm(p.o.eye) == 0) usage("--eye must not be zero"); }
    else if (s == "--view") {
      size_t e = v.find('='); if (e == v.npos || !e || v.substr(0, e).find('/') != v.npos) usage("--view needs name=a0,a1,b0,b1");
      auto q = numbers(v.substr(e + 1), 4); if (!(q[1] > q[0] && q[3] > q[2])) usage("empty view window");
      p.o.views.push_back({v.substr(0, e), {q[0], q[1], q[2], q[3]}});
    } else if (s == "--cut") {
      size_t c = v.find(','); if (c == v.npos || c + 1 >= v.size()) usage("--cut needs block,axis,index");
      size_t x = std::string("ijk").find(v[c + 1]); if (x > 2) usage("--cut: the axis is i, j or k");
      auto q = numbers(v.substr(0, c) + v.substr(c + 2), 2);
      p.o.cut[0] = int(q[0]) - 1; p.o.cut[1] = int(x); p.o.cut[2] = int(q[1]) - 1;
    } else usage("unknown option " + s);
  }
  if (pos.size() != 2 || p.o.every < 0 || p.o.layers < 1) usage("two folders are needed");
  p.o.grid = pos[0]; p.o.out = pos[1];
  p.m = read(pos[0]);
  if (p.o.cut[0] >= 0 && (size_t(p.o.cut[0]) >= p.m.blocks.size() || p.o.cut[2] < 0 || p.o.cut[2] >= p.m.blocks[p.o.cut[0]].n[p.o.cut[1]])) usage("--cut: no such block or index");
  if (p.o.cut[0] < -1) usage("--cut: blocks start at 1");
  p.run();
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "plot: %s\n", e.what());
  return 1;
}
