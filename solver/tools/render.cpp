// Pictures of an airplane solution in perspective, both halves shown (mirrored at y = 0).
//   render GRID_DIR RUN_DIR OUT.png  key=value ...
// keys: eye=x,y,z  at=x,y,z  up=x,y,z  fov=deg  size=W,H  color=cp|grey|reversed (red where the air at the wall moves forward)  range=lo,hi  bubble=0|1 (surface Mach = 1, see-through)
//       cuts=y1,y2,..  (planes coloured by Mach)  box=x0,x1,z0,z1 (part of a cut that is drawn)  mach=lo,hi  half=0|1 (1: one half only)
//       calm=M,d (a cut is left out where its Mach number is within d of M)
// Values are averaged from cells to mesh points inside each block. The picture has a transparent background.
#include <zlib.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct V { float x, y, z; };
static V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static V operator*(float s, V a) { return {s * a.x, s * a.y, s * a.z}; }
static float dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static V unit(V a) { float n = std::sqrt(dot(a, a)); return n > 0 ? (1 / n) * a : a; }

struct Block { int n[3]; std::vector<V> p; std::vector<float> cp, mach, u;
  size_t at(int i, int j, int k) const { return size_t(i) + size_t(n[0]) * (size_t(j) + size_t(n[1]) * size_t(k)); } };
struct Patch { int b, f, r[4]; };

static std::vector<float> list(const std::string& s) { std::vector<float> o; std::stringstream t(s); std::string w; while (getline(t, w, ',')) o.push_back(std::stof(w)); return o; }
template <class T> static void take(std::ifstream& f, T* p, size_t n) { if (!f.read(reinterpret_cast<char*>(p), std::streamsize(n * sizeof(T)))) throw std::runtime_error("file too short"); }

static std::vector<Block> load(const std::string& grid, const std::string& run) {
  std::ifstream g(grid + "/grid.x", std::ios::binary), q(run + "/fields.bin", std::ios::binary);
  if (!g || !q) throw std::runtime_error("cannot open grid.x or fields.bin");
  int nb; take(g, &nb, 1);
  std::vector<Block> B(static_cast<size_t>(nb));
  for (auto& b : B) take(g, b.n, 3);
  size_t cells = 0;
  for (auto& b : B) {
    std::vector<double> x(b.at(0, 0, b.n[2]));
    b.p.resize(x.size());
    for (int d = 0; d < 3; d++) { take(g, x.data(), x.size()); for (size_t i = 0; i < x.size(); i++) (d == 0 ? b.p[i].x : d == 1 ? b.p[i].y : b.p[i].z) = float(x[i]); }
    cells += size_t(b.n[0] - 1) * size_t(b.n[1] - 1) * size_t(b.n[2] - 1);
  }
  std::vector<float> f[5];
  for (auto& v : f) { v.resize(cells); take(q, v.data(), cells); }              // rho, u, v, w, dp
  size_t c = 0;
  for (auto& b : B) {
    std::vector<float> w(b.p.size()); b.cp.assign(b.p.size(), 0); b.mach.assign(b.p.size(), 0); b.u.assign(b.p.size(), 0);
    for (int k = 0; k + 1 < b.n[2]; k++) for (int j = 0; j + 1 < b.n[1]; j++) for (int i = 0; i + 1 < b.n[0]; i++, c++) {
      float cp = f[4][c] / (0.5f * 0.85f * 0.85f), a2 = 1.4f * (1 / 1.4f + f[4][c]) / f[0][c];
      float m = std::sqrt((f[1][c] * f[1][c] + f[2][c] * f[2][c] + f[3][c] * f[3][c]) / a2);
      for (int h = 0; h < 8; h++) { size_t p = b.at(i + (h & 1), j + ((h >> 1) & 1), k + (h >> 2)); w[p]++; b.cp[p] += cp; b.mach[p] += m; b.u[p] += f[1][c] > 0 ? 1.f : -1.f; }
    }
    for (size_t i = 0; i < w.size(); i++) { b.cp[i] /= w[i]; b.mach[i] /= w[i]; b.u[i] /= w[i]; }
  }
  return B;
}
static std::vector<Patch> walls(const std::string& grid) {
  std::ifstream f(grid + "/grid.nmf"); std::vector<Patch> o; std::string l;
  while (getline(f, l)) { std::istringstream s(l); std::string w; Patch p; if (s >> w && w == "WALL" && s >> p.b >> p.f >> p.r[0] >> p.r[1] >> p.r[2] >> p.r[3]) { p.b--; o.push_back(p); } }
  return o;
}

struct Vertex { V p, n; float s; };
struct Image {
  int W, H; std::vector<float> z, rgb, a;            // opaque picture
  std::vector<float> z2; std::vector<V> n2;          // nearest see-through surface
  V eye, X, Y, Z; float scale;
  Image(int w, int h) : W(w), H(h), z(size_t(w * h), 1e30f), rgb(size_t(w * h * 3), 0), a(size_t(w * h), 0), z2(size_t(w * h), 1e30f), n2(size_t(w * h)) {}
  template <class F> void triangle(const Vertex* t, F paint) {
    float x[3], y[3], d[3];
    for (int i = 0; i < 3; i++) { V q = t[i].p - eye; d[i] = dot(q, Z); if (d[i] < 1e-3f) return; x[i] = W * 0.5f + scale * dot(q, X) / d[i]; y[i] = H * 0.5f - scale * dot(q, Y) / d[i]; }
    float A = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
    if (std::fabs(A) < 1e-9f) return;
    int i0 = std::max(0, int(std::floor(std::min({x[0], x[1], x[2]})))), i1 = std::min(W - 1, int(std::ceil(std::max({x[0], x[1], x[2]}))));
    int j0 = std::max(0, int(std::floor(std::min({y[0], y[1], y[2]})))), j1 = std::min(H - 1, int(std::ceil(std::max({y[0], y[1], y[2]}))));
    for (int j = j0; j <= j1; j++) for (int i = i0; i <= i1; i++) {
      float px = i + 0.5f, py = j + 0.5f, w[3];
      w[1] = ((px - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (py - y[0])) / A; w[2] = ((x[1] - x[0]) * (py - y[0]) - (px - x[0]) * (y[1] - y[0])) / A; w[0] = 1 - w[1] - w[2];
      if (w[0] < -1e-4f || w[1] < -1e-4f || w[2] < -1e-4f) continue;
      float iz = w[0] / d[0] + w[1] / d[1] + w[2] / d[2], s = 0; V n{0, 0, 0};
      for (int m = 0; m < 3; m++) { float q = w[m] / d[m] / iz; s += q * t[m].s; n = n + q * t[m].n; }
      paint(size_t(j) * size_t(W) + size_t(i), 1 / iz, s, n);
    }
  }
};
static V ramp(float t, bool diverging) {
  static const V D[5] = {{0.05f, 0.25f, 0.62f}, {0.40f, 0.68f, 0.90f}, {0.95f, 0.95f, 0.93f}, {0.96f, 0.60f, 0.40f}, {0.70f, 0.06f, 0.10f}};
  static const V S[5] = {{0.10f, 0.10f, 0.35f}, {0.15f, 0.42f, 0.65f}, {0.25f, 0.70f, 0.62f}, {0.80f, 0.85f, 0.35f}, {0.98f, 0.55f, 0.15f}};
  t = std::min(std::max(t, 0.f), 1.f) * 4; int i = std::min(int(t), 3); const V* C = diverging ? D : S;
  return C[i] + (t - i) * (C[i + 1] - C[i]);
}
// Pieces of the surface "field f = level" in one mesh cell, cut into six tetrahedra. s is carried along.
template <class E> static void contour(const V* p, const float* f, const float* s, float level, E emit) {
  static const int T[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 6, 7}};
  for (auto& t : T) {
    int in[4], out[4], a = 0, b = 0;
    for (int m : t) (f[m] > level ? in[a++] : out[b++]) = m;
    if (!a || !b) continue;
    auto cut = [&](int u, int v) { float q = (level - f[u]) / (f[v] - f[u]); return Vertex{p[u] + q * (p[v] - p[u]), {0, 0, 0}, s[u] + q * (s[v] - s[u])}; };
    Vertex q[4]; int n = 3;
    if (a == 1) for (int m = 0; m < 3; m++) q[m] = cut(in[0], out[m]);
    else if (b == 1) for (int m = 0; m < 3; m++) q[m] = cut(out[0], in[m]);
    else { q[0] = cut(in[0], out[0]); q[1] = cut(in[0], out[1]); q[2] = cut(in[1], out[1]); q[3] = cut(in[1], out[0]); n = 4; }
    V N = unit(cross(q[1].p - q[0].p, q[2].p - q[0].p));
    for (auto& v : q) v.n = N;
    emit(q); if (n == 4) { Vertex r[3] = {q[0], q[2], q[3]}; emit(r); }
  }
}
static void png(const std::string& path, int W, int H, const std::vector<uint8_t>& rgba) {
  std::vector<uint8_t> raw; raw.reserve(size_t(H) * (size_t(W) * 4 + 1));
  for (int j = 0; j < H; j++) { raw.push_back(0); raw.insert(raw.end(), rgba.begin() + long(j) * W * 4, rgba.begin() + long(j + 1) * W * 4); }
  uLongf n = compressBound(raw.size()); std::vector<uint8_t> z(n);
  if (compress2(z.data(), &n, raw.data(), raw.size(), 9) != Z_OK) throw std::runtime_error("compression failed");
  FILE* f = fopen(path.c_str(), "wb"); if (!f) throw std::runtime_error("cannot write " + path);
  auto be = [](uint32_t v) { return std::vector<uint8_t>{uint8_t(v >> 24), uint8_t(v >> 16), uint8_t(v >> 8), uint8_t(v)}; };
  auto chunk = [&](const char* t, std::vector<uint8_t> d) {
    auto l = be(uint32_t(d.size())); fwrite(l.data(), 1, 4, f); d.insert(d.begin(), t, t + 4); fwrite(d.data(), 1, d.size(), f);
    auto c = be(uint32_t(crc32(0, d.data(), uInt(d.size())))); fwrite(c.data(), 1, 4, f); };
  fwrite("\x89PNG\r\n\x1a\n", 1, 8, f);
  auto h = be(uint32_t(W)), h2 = be(uint32_t(H)); h.insert(h.end(), h2.begin(), h2.end()); for (int v : {8, 6, 0, 0, 0}) h.push_back(uint8_t(v));
  z.resize(n); chunk("IHDR", h); chunk("IDAT", z); chunk("IEND", {}); fclose(f);
}

int main(int argc, char** argv) try {
  if (argc < 4) { fprintf(stderr, "render GRID_DIR RUN_DIR OUT.png key=value ...\n"); return 2; }
  std::map<std::string, std::string> K = {{"eye", "-14,13,9"}, {"at", "4.9,0,0.4"}, {"up", "0,0,1"}, {"fov", "15"}, {"size", "1800,1000"}, {"color", "cp"}, {"range", "-1,1"},
                                          {"bubble", "0"}, {"cuts", ""}, {"box", "-1,11,-2,4"}, {"mach", "0,1.4"}, {"half", "0"}, {"calm", "0.85,0"}};
  for (int i = 4; i < argc; i++) { std::string a = argv[i]; size_t e = a.find('='); if (e == std::string::npos || !K.count(a.substr(0, e))) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; } K[a.substr(0, e)] = a.substr(e + 1); }
  const int SS = 3;
  auto sz = list(K["size"]), e = list(K["eye"]), a = list(K["at"]), u = list(K["up"]), rg = list(K["range"]), mr = list(K["mach"]), bx = list(K["box"]), calm = list(K["calm"]);
  int W = int(sz.at(0)), H = int(sz.at(1));
  Image I(W * SS, H * SS);
  I.eye = {e.at(0), e.at(1), e.at(2)}; I.Z = unit(V{a.at(0), a.at(1), a.at(2)} - I.eye); I.X = unit(cross(I.Z, V{u.at(0), u.at(1), u.at(2)})); I.Y = cross(I.X, I.Z);
  I.scale = I.H * 0.5f / std::tan(std::stof(K["fov"]) * float(M_PI) / 360);
  auto B = load(argv[1], argv[2]);
  int sides = K["half"] == "1" ? 1 : 2;
  V light = unit(-1.f * I.Z + 0.9f * I.Y - 0.5f * I.X);
  auto shade = [&](V n) { n = unit(n); if (dot(n, I.Z) > 0) n = -1.f * n; float l = 0.5f + 0.5f * dot(n, light), g = std::max(0.f, dot(n, unit(light - I.Z))); return std::pair<float, float>(0.42f + 0.62f * l, 0.16f * std::pow(g, 40.f)); };
  bool grey = K["color"] == "grey", reversed = K["color"] == "reversed";
  auto put = [&](size_t q, float z, V c, float k, float g) { if (z < I.z[q]) { I.z[q] = z; I.a[q] = 1; I.rgb[3 * q] = c.x * k + g; I.rgb[3 * q + 1] = c.y * k + g; I.rgb[3 * q + 2] = c.z * k + g; } };
  // Normals and values at patch edges are shared between patches unless the surface has a corner there.
  struct Shared { V n; float s; };
  std::map<std::array<float, 3>, std::vector<Shared>> edge; std::vector<std::array<int, 2>> dims; std::vector<std::vector<Vertex>> skins;
  for (auto& w : walls(argv[1])) {
    Block& b = B[size_t(w.b)]; int d = (w.f - 1) / 2, fixed = d == 0 ? 2 : d == 1 ? 0 : 1, A = d == 0 ? 0 : d == 1 ? 1 : 2, C = d == 0 ? 1 : d == 1 ? 2 : 0;
    int n1 = w.r[1] - w.r[0] + 1, n2 = w.r[3] - w.r[2] + 1; std::vector<Vertex> v(size_t(n1) * size_t(n2));
    for (int q = 0; q < n2; q++) for (int p = 0; p < n1; p++) { int i[3]; i[fixed] = w.f % 2 ? 0 : b.n[fixed] - 1; i[A] = w.r[0] - 1 + p; i[C] = w.r[2] - 1 + q; size_t m = b.at(i[0], i[1], i[2]); v[size_t(p + n1 * q)] = {b.p[m], {0, 0, 0}, reversed ? b.u[m] : b.cp[m]}; }
    for (int q = 0; q + 1 < n2; q++) for (int p = 0; p + 1 < n1; p++) {
      Vertex *a0 = &v[size_t(p + n1 * q)], *c = a0 + n1; V n = cross(c[1].p - a0->p, c[0].p - a0[1].p);
      for (Vertex* m : {a0, a0 + 1, c, c + 1}) m->n = m->n + n; }
    for (auto& m : v) { if (std::fabs(m.p.y) < 1e-6f) m.n.y = 0; m.n = unit(m.n); }
    for (int q = 0; q < n2; q++) for (int p = 0; p < n1; p++) if (!q || !p || q == n2 - 1 || p == n1 - 1) { auto& m = v[size_t(p + n1 * q)]; edge[{m.p.x, m.p.y, m.p.z}].push_back({m.n, m.s}); }
    dims.push_back({n1, n2}); skins.push_back(std::move(v));
  }
  for (size_t f = 0; f < skins.size(); f++) {
    auto& v = skins[f]; int n1 = dims[f][0], n2 = dims[f][1];
    for (int q = 0; q < n2; q++) for (int p = 0; p < n1; p++) if (!q || !p || q == n2 - 1 || p == n1 - 1) {
      auto& m = v[size_t(p + n1 * q)]; V n{0, 0, 0}; float c = 0; int k = 0;
      for (auto& e : edge[{m.p.x, m.p.y, m.p.z}]) if (std::fabs(dot(e.n, m.n)) > 0.8f) { n = n + (dot(e.n, m.n) > 0 ? 1.f : -1.f) * e.n; c += e.s; k++; }
      if (k) { m.n = unit(n); m.s = c / float(k); } }
    for (int s = 0; s < sides; s++) {
      for (int q = 0; q + 1 < n2; q++) for (int p = 0; p + 1 < n1; p++) {
        Vertex* a0 = &v[size_t(p + n1 * q)]; Vertex t[2][3] = {{a0[0], a0[1], a0[n1 + 1]}, {a0[0], a0[n1 + 1], a0[n1]}};
        for (auto& x : t) I.triangle(x, [&](size_t k, float z, float c, V n) { auto l = shade(n); put(k, z, grey || (reversed && c >= 0) ? V{0.78f, 0.80f, 0.83f} : reversed ? V{0.85f, 0.12f, 0.12f} : ramp((c - rg[0]) / (rg[1] - rg[0]), true), l.first, l.second); });
      }
      for (auto& m : v) { m.p.y = -m.p.y; m.n.y = -m.n.y; }
    }
  }
  bool bubble = K["bubble"] == "1"; auto cuts = K["cuts"].empty() ? std::vector<float>() : list(K["cuts"]);
  if (bubble || !cuts.empty()) for (auto& b : B)
    for (int k = 0; k + 1 < b.n[2]; k++) for (int j = 0; j + 1 < b.n[1]; j++) for (int i = 0; i + 1 < b.n[0]; i++) {
      V p[8]; float m[8], y[8], lo = 1e9f, hi = -1e9f, yl = 1e9f, yh = -1e9f;
      for (int h = 0; h < 8; h++) { size_t q = b.at(i + (h & 1), j + ((h >> 1) & 1), k + (h >> 2)); p[h] = b.p[q]; m[h] = b.mach[q]; y[h] = p[h].y; lo = std::min(lo, m[h]); hi = std::max(hi, m[h]); yl = std::min(yl, y[h]); yh = std::max(yh, y[h]); }
      if (bubble && lo <= 1 && hi > 1) for (int s = 0; s < sides; s++) {
        contour(p, m, m, 1.f, [&](Vertex* t) { I.triangle(t, [&](size_t q, float z, float, V n) { if (z < I.z2[q]) { I.z2[q] = z; I.n2[q] = n; } }); });
        for (auto& x : p) x.y = -x.y; }
      for (float c : cuts) if (yl <= c && yh > c) contour(p, y, m, c, [&](Vertex* t) {
        I.triangle(t, [&](size_t q, float z, float s, V) {
          if (std::fabs(s - calm.at(0)) < calm.at(1)) return;
          int px = int(q % size_t(I.W)), py = int(q / size_t(I.W));
          V r = I.Z + ((px + 0.5f - I.W * 0.5f) / I.scale) * I.X - ((py + 0.5f - I.H * 0.5f) / I.scale) * I.Y, w = I.eye + z * r;
          if (w.x > bx[0] && w.x < bx[1] && w.z > bx[2] && w.z < bx[3]) put(q, z, ramp((s - mr[0]) / (mr[1] - mr[0]), false), 1, 0); }); });
    }
  std::vector<uint8_t> o(size_t(W) * size_t(H) * 4);
  for (int j = 0; j < H; j++) for (int i = 0; i < W; i++) {
    float c[4] = {0, 0, 0, 0};
    for (int y = 0; y < SS; y++) for (int x = 0; x < SS; x++) {
      size_t q = size_t(j * SS + y) * size_t(I.W) + size_t(i * SS + x); float r[3] = {I.rgb[3 * q], I.rgb[3 * q + 1], I.rgb[3 * q + 2]}, al = I.a[q];
      if (I.z2[q] < I.z[q]) { auto l = shade(I.n2[q]); float t = 0.38f, col[3] = {0.20f, 0.62f, 0.45f}, na = t + al * (1 - t); for (int d = 0; d < 3; d++) r[d] = (col[d] * l.first * t + l.second * t + r[d] * al * (1 - t)) / na; al = na; }
      for (int d = 0; d < 3; d++) c[d] += std::min(r[d], 1.f) * al; c[3] += al;
    }
    for (int d = 0; d < 3; d++) o[size_t(4 * (j * W + i) + d)] = uint8_t(255 * (c[3] > 0 ? c[d] / c[3] : 0) + 0.5f);
    o[size_t(4 * (j * W + i) + 3)] = uint8_t(255 * c[3] / (SS * SS) + 0.5f);
  }
  // Cut away the empty margin.
  int x0 = W, x1 = -1, y0 = H, y1 = -1;
  for (int j = 0; j < H; j++) for (int i = 0; i < W; i++) if (o[size_t(4 * (j * W + i) + 3)]) { x0 = std::min(x0, i); x1 = std::max(x1, i); y0 = std::min(y0, j); y1 = std::max(y1, j); }
  if (x1 < 0) throw std::runtime_error("nothing in view");
  int w2 = x1 - x0 + 1, h2 = y1 - y0 + 1; std::vector<uint8_t> t;
  for (int j = y0; j <= y1; j++) t.insert(t.end(), o.begin() + 4L * (long(j) * W + x0), o.begin() + 4L * (long(j) * W + x1 + 1));
  png(argv[3], w2, h2, t); return 0;
} catch (std::exception& x) { fprintf(stderr, "render: %s\n", x.what()); return 1; }
