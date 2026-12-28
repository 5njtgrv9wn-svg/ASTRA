// NASA CRM with its horizontal tail: bin/gentail3d crm_wbt <coarse|medium|fine> <grids root> <folder of the wing-body grid> [NAME=value ...]
//
// The wing-body grid made by genwb3d is read from its file and kept bit for bit, except for a patch behind the wing: 2 A cells
// around the wing section, centred on the tail edge of the body, times the last B cells before the symmetry plane, on every
// shell. In that patch (mesh/crm_layout.md, "Version with tail"):
//   core    2 A x B cells like the ones taken out, pushed aft, at the tail edge of the body
//   wrap    M further layers between core and the kept grid, from the top to the bottom centre line, over the tail's chord
//   finger  p x q cells of the wrap, from the body to shell K1, are left out and filled by layers around the tail: a ring of
//           2 (p + q) columns whose rows run up the tail and over the rim of its cap, and p x q columns on the cap
// Places in the patch are given in index space: a = i minus the tail edge's i, b = cells from the symmetry plane.
#define GENWB3D_AS_PART
#include "genwb3d.cpp"
#include "tailrows3d.hpp"
#include "touch3d.hpp"

namespace {
double smooth(double t) { t = std::clamp(t, 0.0, 1.0); return t * t * (3 - 2 * t); }
struct P2 { double a = 0, b = 0; };
P2 mix(const P2& p, const P2& q, double t) { return {p.a + t * (q.a - p.a), p.b + t * (q.b - p.b)}; }
Vec3 mix(const Vec3& p, const Vec3& q, double t) { return add(p, sub(q, p), t); }
void parallel(int n, const std::function<void(int)>& f) { Builder::parallel(n, f); }

Grid read_grid(const std::string& dir) {
  std::ifstream f(dir + "/grid.x", std::ios::binary); if (!f) throw std::runtime_error("no grid in " + dir);
  int nb = 0; f.read((char*)&nb, 4); std::vector<std::array<int, 3>> d(static_cast<size_t>(nb)); f.read((char*)d.data(), 12 * nb); Grid g;
  for (auto& q : d) g.blocks.emplace_back(q[0], q[1], q[2]);
  for (Block& B : g.blocks) for (double Vec3::*c : {&Vec3::x, &Vec3::y, &Vec3::z}) { Vec v(B.p.size()); f.read((char*)v.data(), long(8 * v.size())); for (size_t n = 0; n < v.size(); ++n) B.p[n].*c = v[n]; }
  if (!f) throw std::runtime_error("short grid file in " + dir);
  return g;
}

// The shells of the wing-body grid behind the wing as smooth surfaces over (a, b).
struct Field {
  int n, nj, kin, nk, mid = 0, e1 = 0, e2 = 0;          // e1, e2: a of the lower and the upper end of the tail edge
  const Block &in, &out; Vec d;                         // d: distance of shell k from the body, along the line behind the tail
  Field(const Grid& g, const std::vector<Vec3>& edge, int shift) : n(g.blocks[0].ni - 1), nj(g.blocks[0].nj), kin(g.blocks[0].nk - 1), nk(g.blocks[0].nk + g.blocks[1].nk - 1), in(g.blocks[0]), out(g.blocks[1]) {
    for (int i = 0; i < n; ++i) if (in.at(i, nj - 1, kin * 2 / 3).x > in.at(mid, nj - 1, kin * 2 / 3).x) mid = i;
    mid += shift;                                        // the patch need not be centred on the tail edge
    auto near = [&](const Vec3& p) { int best = 0; double w = 1e9; for (int a = -n / 4; a <= n / 4; ++a) { const double q = norm(sub(node(a, 0, 0), p)); if (q < w) { w = q; best = a; } } if (w > 1e-3) throw std::runtime_error("no node on an end of the tail edge"); return best; };
    e2 = near(edge[0]); e1 = near(edge[1]); if (e1 > e2) std::swap(e1, e2);
    for (int k = 0; k < nk; ++k) d.push_back(k ? d.back() + norm(sub(node(0, 0, k), node(0, 0, k - 1))) : 0);
  }
  const Vec3& node(int a, int b, int k) const { const int i = ((a + mid) % n + n) % n, j = nj - 1 - b; return k <= kin ? in.at(i, j, k) : out.at(i, j, k - kin); }
  Vec3 at(double a, double b, int k) const {
    b = std::max(b, 0.0); const int i = int(std::floor(a)), j = int(b); const double s = a - i, t = b - j;
    auto cubic = [](double x, double* w) { w[0] = -x * (x - 1) * (x - 2) / 6; w[1] = (x + 1) * (x - 1) * (x - 2) / 2; w[2] = -(x + 1) * x * (x - 2) / 2; w[3] = (x + 1) * x * (x - 1) / 6; };
    double wa[4], wl[4] = {0, 0, 0, 0}, wb[4]; cubic(s, wa); cubic(t, wb);
    bool turn = false;                                   // next to an end of the tail edge the stencil must not reach across it
    for (int e : {e1, e2}) { if (i == e) { wl[1] = (s - 1) * (s - 2) / 2; wl[2] = -s * (s - 2); wl[3] = s * (s - 1) / 2; turn = true; } else if (i + 1 == e) { wl[0] = s * (s - 1) / 2; wl[1] = 1 - s * s; wl[2] = s * (s + 1) / 2; wl[3] = 0; turn = true; } }
    if (j == 0) { wb[0] = 0; wb[1] = (t - 1) * (t - 2) / 2; wb[2] = -t * (t - 2); wb[3] = t * (t - 1) / 2; }
    Vec3 r;
    for (int q = 0; q < 4; ++q) {
      const int row = j + q - 1; if (row < 0 || wb[q] == 0) continue;
      const double f = turn ? (row == 0 ? 1.0 : row == 1 ? 0.5 : 0.0) : 0.0;
      for (int c = 0; c < 4; ++c) { const double w = wb[q] * (wa[c] + f * (wl[c] - wa[c])); if (w != 0) r = add(r, node(i + c - 1, row, k), w); }
    }
    if (b == 0) r.y = 0;
    return r;
  }
  // Nearest place on shell k, from a guess.
  P2 foot(const Vec3& p, int k, P2 q) const {
    double best = 1e300; auto far = [&](const P2& x) { const Vec3 v = sub(at(x.a, x.b, k), p); return dot(v, v); }; best = far(q);
    for (int it = 0; it < 40; ++it) {
      const double h = 1e-4; const Vec3 o = at(q.a, q.b, k), A = add({0, 0, 0}, sub(at(q.a + h, q.b, k), at(q.a - h, q.b, k)), 0.5 / h), C = add({0, 0, 0}, sub(at(q.a, q.b + h, k), o), 1 / h), r = sub(p, o);
      const double aa = dot(A, A), ac = dot(A, C), cc = dot(C, C), D = aa * cc - ac * ac + 1e-300; double da = (dot(A, r) * cc - dot(C, r) * ac) / D, db = (dot(C, r) * aa - dot(A, r) * ac) / D;
      const double big = std::max(std::abs(da), std::abs(db)); if (big > 0.7) { da *= 0.7 / big; db *= 0.7 / big; }
      bool ok = false; for (double f = 1; f > 1e-4; f /= 4) { const P2 x{q.a + f * da, std::max(0.0, q.b + f * db)}; const double w = far(x); if (w < best) { best = w; q = x; ok = true; break; } }
      if (!ok || big < 1e-10) break;
    }
    return q;
  }
};

struct CrmWithTail : CrmWingBody {
  Wing t; ShapeSurface tc;
  explicit CrmWithTail(const std::string& file = "model/shapes/crm_wbt.bsp") : CrmWingBody(file), t(g.surfaces.at("tail")), tc(g.surfaces.at("tail_tip")) {}
  const WingSurface& wing() const override { return t; }
  const Surface3* cap() const override { return &tc; }
  double y_root() const override { return t.ys[0]; }
};

// Cells per level: half width A and depth B of the patch in cells of the wing-body grid, p x q of the box, cells of the wrap ahead
// of and behind it, shells below its top, layers on the tail, rows on the cap's ring, cells on the trailing edge.
struct TailSize { int A, B, p, q, ahead, behind, K1, L, nr, base; };
const std::map<std::string, TailSize> kTail = {
  {"coarse", {12, 10, 16, 28, 5, 4, 70, 52, 5, 6}},
  {"medium", {16, 14, 20, 36, 6, 5, 74, 56, 6, 8}},
  {"fine", {24, 16, 24, 36, 6, 6, 72, 54, 6, 12}},
  {"display", {42, 17, 36, 54, 7, 7, 104, 62, 8, 16}},     // the largest mesh; its wing-body part is kDisplay in genwb3d.cpp
};

struct Tail {
  CrmWithTail plane; Grid old; Field F; TailSize T; double h; Tune t; std::string level;
  int M, nu, n, m, nx, Kr, NK, kc = 0;                   // wrap layers; cells across it; columns round the tail; across and along its cap; rows on the tail
  std::vector<Vec3> W, C;                                // wrap (u, layer, k), core (c, row, k)
  Tail(const std::string& lev, const std::string& from, const Tune& t_) : old(read_grid(from)), F(old, plane.tail_edge(), int(t_.at("SHIFT"))), T(kTail.at(lev)), h(Builder::size_of(lev).h), t(t_), level(lev) {
    for (auto [name, v] : std::initializer_list<std::pair<const char*, int*>>{{"K1", &T.K1}, {"L", &T.L}, {"NR", &T.nr}, {"P", &T.p}, {"Q", &T.q}, {"A", &T.A}, {"B", &T.B}}) if (t.at(name) > 0) *v = int(t.at(name));
    const bool fine = level == "fine" || level == "display";
    for (auto [name, f, other] : std::initializer_list<std::tuple<const char*, double, double>>{{"X1", 8.94, 8.99}, {"WANT", 36, 40}, {"TURNS", 10, 3}}) if (t.at(name) <= 0) t.at(name) = fine ? f : other;
    if (t.at("RIM0") <= 0) t.at("RIM0") = level == "coarse" ? 0.005 : level == "display" ? 0.0006 : 0.0025;
    if (t.at("RIM") <= 0) t.at("RIM") = level == "display" ? 0.0008 : 0.0025;
    // Near the tail edge the cells have the same lengths on display as on fine, so the core there does not grow with the cell count.
    if (t.at("CA0") <= 0) t.at("CA0") = level == "display" ? 3.1 * 336 / F.n : 4.6;
    if (t.at("CA1") <= 0) t.at("CA1") = level == "display" ? 2.6 * 336 / F.n : 3.8;
    M = T.ahead + T.q + T.behind; nu = 2 * (T.A + T.B); n = 2 * (T.p + T.q); m = T.p; nx = T.q; Kr = T.K1 - T.nr; NK = F.nk;
    while (F.d[kc] < t.at("SPLIT")) ++kc;
    std::printf("tail edge at i %d, its ends at a = %d and %d; rows follow the shells up to %d (%.3g from the body)\n", F.mid + 1, F.e1, F.e2, kc + 1, F.d[kc]);
  }
  Vec3& w(int u, int s, int k) { return W[u + size_t(nu + 1) * (s + size_t(M + 1) * k)]; }
  Vec3& c(int x, int r, int k) { return C[x + size_t(2 * T.A + 1) * (r + size_t(T.B + 1) * k)]; }

  // ---- places in index space ----
  static constexpr int NP = 9;                           // layers of the ring around the tail in the plan
  struct Plan { std::vector<P2> wrap, core, ring; };     // (u, layer), (c, row), (column round the tail, layer from tail to box)
  P2& pw(Plan& p, int u, int s) const { return p.wrap[u + size_t(nu + 1) * s]; }
  P2& pc(Plan& p, int x, int r) const { return p.core[x + size_t(2 * T.A + 1) * r]; }
  // box: its corners, top ahead, top behind, bottom ahead, bottom behind; end: half width and depth of the core.
  Plan plan(const std::array<P2, 4>& box, const std::array<double, 4>* crown, double a0, double a1, double b1, const std::vector<int>& shells, const std::vector<P2>& tail, const std::array<double, 2>& bend = {0, 0}) const {
    Plan p; p.wrap.resize(size_t(nu + 1) * (M + 1)); p.core.resize(size_t(2 * T.A + 1) * (T.B + 1));
    const int A = T.A, B = T.B, uc = A + B, u0 = uc - T.p / 2, u1 = uc + T.p / 2, s0 = T.ahead, s1 = T.ahead + T.q; const double am = 0.5 * (F.e1 + F.e2);
    auto outer = [&](int u) { return u <= B ? P2{double(A), double(u)} : u <= B + 2 * A ? P2{double(A + B - u), double(B)} : P2{-double(A), double(nu - u)}; };
    // Core: columns with nodes on the ends of the tail edge.
    const int ne = 2 * int(std::lround(0.21 * A)), c1 = A - ne, c2 = A + ne;                                       // c runs from top to bottom, like u
    auto col = [&](int x, double r) {                    // r: 0 at the symmetry plane, 1 at the front of the core
      const double top = am + a0 + r * (a1 - a0), bot = am - a0 - r * (a1 - a0), hi = F.e2 + r * 0.25 * (top - F.e2), lo = F.e1 + r * 0.25 * (bot - F.e1);
      return x <= c1 ? top + (hi - top) * x / c1 : x <= c2 ? hi + (lo - hi) * (x - c1) / (c2 - c1) : lo + (bot - lo) * (x - c2) / (2 * A - c2);
    };
    for (int r = 0; r <= B; ++r) for (int x = 0; x <= 2 * A; ++x) pc(p, x, r) = {col(x, double(r) / B), b1 * r / B};
    auto inner = [&](int u) { return u <= B ? pc(p, 0, u) : u <= B + 2 * A ? pc(p, u - B, B) : pc(p, 2 * A, nu - u); };
    // Lines through the wrap: along the sides of the box, elsewhere in the same proportions.
    const double f0 = t.at("FA"), f1 = t.at("FB");
    auto part = [&](int s, double g0, double g1) { return s <= s0 ? g0 * s / s0 : s <= s1 ? g0 + (g1 - g0) * (s - s0) / (s1 - s0) : g1 + (1 - g1) * (s - s1) / (M - s1); };
    auto side = [&](int u, const P2& f, const P2& b) { std::vector<P2> l; for (int s = 0; s <= M; ++s) l.push_back(s <= s0 ? mix(outer(u), f, double(s) / s0) : s <= s1 ? mix(f, b, double(s - s0) / (s1 - s0)) : mix(b, inner(u), double(s - s1) / (M - s1))); return l; };
    auto free = [&](int u) { std::vector<P2> l; for (int s = 0; s <= M; ++s) l.push_back(mix(outer(u), inner(u), part(s, f0, f1))); return l; };
    // With the places of the symmetry line beside the box given, the lines from the corners of the kept grid pass between them and the box.
    auto edge = [&](int u, int corner, const P2& f, const P2& b) { return crown ? side(u, u == 0 || u == nu ? P2{(*crown)[size_t(corner)], 0} : mix(f, P2{(*crown)[size_t(corner)], 0}, 0.35), u == 0 || u == nu ? P2{(*crown)[size_t(corner) + 1], 0} : mix(b, P2{(*crown)[size_t(corner) + 1], 0}, 0.35)) : free(u); };
    const std::vector<std::pair<int, std::vector<P2>>> key{{0, edge(0, 0, box[0], box[1])}, {B, edge(B, 0, box[0], box[1])}, {u0, side(u0, box[0], box[1])}, {u1, side(u1, box[2], box[3])}, {nu - B, edge(nu - B, 2, box[2], box[3])}, {nu, edge(nu, 2, box[2], box[3])}};
    for (size_t q = 0; q + 1 < key.size(); ++q) for (int u = key[q].first; u <= key[q + 1].first; ++u) for (int s = 0; s <= M; ++s) {
      const double x = double(u - key[q].first) / (key[q + 1].first - key[q].first), y = double(s) / M; const auto &l = key[q].second, &r = key[q + 1].second;
      const double hump = key[q].first == u0 ? 4 * x * (1 - x) * (s <= s0 ? bend[0] * s / s0 : s <= s1 ? bend[0] + (bend[1] - bend[0]) * (s - s0) / (s1 - s0) : bend[1] * (M - s) / (M - s1)) : 0;
      const P2 o0 = mix(l[0], r[0], x), i0 = mix(l[M], r[M], x), o = outer(u), i = inner(u); P2 v = mix(l[s], r[s], x);
      v.a += (1 - y) * (o.a - o0.a) + y * (i.a - i0.a); v.b += (1 - y) * (o.b - o0.b) + y * (i.b - i0.b) + hump; pw(p, u, s) = v;
    }
    p.ring.resize(size_t(n) * (NP + 1));
    for (int i = 0; i < n; ++i) { const auto [u, s] = place(i, u0, s0, s1); for (int l = 0; l <= NP; ++l) p.ring[i + size_t(n) * l] = mix(tail[i], pw(p, u, s), std::pow(double(l) / NP, 1.7)); }
    relax(p, shells); return p;
  }
  // Moves the places so that the cells on the given shells are close to rectangles of the sizes they have now. The border with the
  // kept grid, the tail and the ends of the tail edge stay.
  mutable bool open = false;                             // a plan for shells beyond the box, where the wrap has no hole
  mutable int sweeps = 0;
  mutable double want = 0;                               // angle below which cells gain weight in the plan being made
  void relax(Plan& p, const std::vector<int>& shells) const {
    const int A = T.A, B = T.B, uc = A + B, u0 = uc - T.p / 2, u1 = uc + T.p / 2, s0 = T.ahead, s1 = T.ahead + T.q, ne = 2 * int(std::lround(0.21 * A)); const size_t nw = p.wrap.size();
    std::vector<P2> x = p.wrap; x.insert(x.end(), p.core.begin(), p.core.end()); const size_t nc = x.size(); x.insert(x.end(), p.ring.begin(), p.ring.end()); std::vector<int> of(x.size()); for (size_t q = 0; q < of.size(); ++q) of[q] = int(q);
    auto iw = [&](int u, int s) { return u + (nu + 1) * s; };
    auto ic = [&](int c, int r) { return int(nw) + c + (2 * A + 1) * r; };
    for (int u = 0; u <= nu; ++u) of[u <= B ? ic(0, u) : u <= B + 2 * A ? ic(u - B, B) : ic(2 * A, nu - u)] = iw(u, M);
    auto ir = [&](int i, int l) { return int(nc) + (i + n) % n + n * l; };
    for (int i = 0; i < n; ++i) { const auto [u, s] = place(i, u0, s0, s1); of[ir(i, NP)] = iw(u, s); }
    std::vector<char> fix(x.size(), 0), line(x.size(), 0);
    for (int u = 0; u <= nu; ++u) fix[iw(u, 0)] = 1;
    for (int s = 0; s <= M; ++s) line[iw(0, s)] = line[iw(nu, s)] = 1;
    for (int c = 0; c <= 2 * A; ++c) line[of[ic(c, 0)]] = 1;
    fix[ic(A - ne, 0)] = fix[ic(A + ne, 0)] = 1;
    for (int i = 0; i < n; ++i) fix[ir(i, 0)] = 1;
    struct Quad { int v[4]; }; std::vector<Quad> Q;
    for (int s = 0; s < M; ++s) for (int u = 0; u < nu; ++u) if (open || s < s0 || s >= s1 || u < u0 || u >= u1) Q.push_back({{iw(u, s), iw(u + 1, s), iw(u + 1, s + 1), iw(u, s + 1)}});
    for (int r = 0; r < B; ++r) for (int c = 0; c < 2 * A; ++c) Q.push_back({{of[ic(c, r + 1)], of[ic(c + 1, r + 1)], of[ic(c + 1, r)], of[ic(c, r)]}});
    if (!open) for (int l = 0; l < NP; ++l) for (int i = 0; i < n; ++i) Q.push_back({{of[ir(i, l)], of[ir(i, l + 1)], of[ir(i + 1, l + 1)], of[ir(i + 1, l)]}});
    std::vector<std::vector<std::pair<int, int>>> at(x.size()); for (int q = 0; q < int(Q.size()); ++q) for (int k = 0; k < 4; ++k) at[Q[q].v[k]].push_back({q, k});
    const int S = int(shells.size()); std::vector<Vec3> X(x.size() * S); auto place = [&](const P2& q, int s) { return F.at(q.a, q.b, shells[s]); };
    for (size_t q = 0; q < x.size(); ++q) for (int s = 0; s < S; ++s) X[q * S + s] = place(x[q], s);
    std::vector<double> len(Q.size() * 4 * S), L2(len.size());
    auto lengths = [&](std::vector<double>& l) { for (size_t q = 0; q < Q.size(); ++q) for (int k = 0; k < 4; ++k) for (int s = 0; s < S; ++s) l[(q * 4 + k) * S + s] = std::log(norm(sub(X[size_t(Q[q].v[(k + 1) & 3]) * S + s], X[size_t(Q[q].v[k]) * S + s])) + 1e-12); };
    lengths(len);
    // Lengths wanted: those of now, smoothed over neighbouring nodes.
    for (int it = 0; it < int(t.at("EVENS")); ++it) for (int par : {0, 1}) for (int s = 0; s < S; ++s) {
      Vec sum(x.size(), 0), cnt(x.size(), 0);
      for (size_t q = 0; q < Q.size(); ++q) for (int k : {par, par + 2}) for (int e : {k, (k + 1) & 3}) { sum[Q[q].v[e]] += len[(q * 4 + k) * S + s]; cnt[Q[q].v[e]] += 1; }
      for (size_t q = 0; q < Q.size(); ++q) for (int k : {par, par + 2}) len[(q * 4 + k) * S + s] = 0.5 * (sum[Q[q].v[k]] / cnt[Q[q].v[k]] + sum[Q[q].v[(k + 1) & 3]] / cnt[Q[q].v[(k + 1) & 3]]);
    }
    double delta = 0.5; Vec count(Q.size(), 1.0);
    auto cost = [&](int a, const std::vector<Vec3>& y) {
      double e = 0;
      for (auto [q, k] : at[a]) for (int s = 0; s < S; ++s) {
        Vec3 v[4]; for (int r = 0; r < 4; ++r) v[r] = r == k ? y[s] : X[size_t(Q[q].v[r]) * S + s];
        const Vec3 no = normal_[size_t(q) * S + s];
        for (int r : {k, (k + 1) & 3, (k + 3) & 3}) {
          const Vec3 f = sub(v[(r + 1) & 3], v[r]), g = sub(v[(r + 3) & 3], v[r]); const double lf = std::exp(len[(size_t(q) * 4 + r) * S + s]), lg = std::exp(len[(size_t(q) * 4 + ((r + 3) & 3)) * S + s]);
          const double J = dot(cross(f, g), no) / (lf * lg), H = 0.5 * (J + std::sqrt(J * J + delta * delta)); e += count[size_t(q)] * ((dot(f, f) / (lf * lf) + dot(g, g) / (lg * lg)) / H + 0.5 * (J * J + 1) / H);
        }
      }
      return e;
    };
    normal_.assign(Q.size() * S, {});
    for (int it = 0; it < sweeps; ++it) {
      delta = std::max(0.02, 0.5 * std::pow(0.9, it));
      if (it % 10 == 0) for (size_t q = 0; q < Q.size(); ++q) for (int s = 0; s < S; ++s) {     // outward normal of the shell at the cell
        P2 o{0, 0}; for (int v : Q[q].v) { o.a += x[v].a / 4; o.b += x[v].b / 4; } const double e = 0.02;
        normal_[q * S + s] = unit(cross(sub(place({o.a - e, o.b}, s), place({o.a + e, o.b}, s)), sub(place({o.a, std::max(0.0, o.b - e)}, s), place({o.a, o.b + e}, s))));
        if (dot(normal_[q * S + s], sub(F.at(o.a, o.b, shells[s] + 1), F.at(o.a, o.b, shells[s]))) < 0) normal_[q * S + s] = add({0, 0, 0}, normal_[q * S + s], -1);
      }
      if (it == 0) { double sum = 0; for (size_t q = 0; q < Q.size(); ++q) { const Vec3 &a = X[size_t(Q[q].v[0]) * S], &b = X[size_t(Q[q].v[1]) * S], &d = X[size_t(Q[q].v[3]) * S]; sum += dot(cross(sub(b, a), sub(d, a)), normal_[q * S]) > 0 ? 1 : -1; } if (sum < 0) for (auto& v : normal_) v = add({0, 0, 0}, v, -1); turned = sum < 0; }
      else if (it % 10 == 0 && turned) for (auto& v : normal_) v = add({0, 0, 0}, v, -1);
      if (it > 20 && it % 5 == 0) for (size_t q = 0; q < Q.size(); ++q) {       // poor cells count more
        double sn = 1; for (int s = 0; s < S; ++s) for (int k = 0; k < 4; ++k) { const Vec3 f = sub(X[size_t(Q[q].v[(k + 1) & 3]) * S + s], X[size_t(Q[q].v[k]) * S + s]), g = sub(X[size_t(Q[q].v[(k + 3) & 3]) * S + s], X[size_t(Q[q].v[k]) * S + s]); sn = std::min(sn, dot(cross(f, g), normal_[q * S + s]) / (norm(f) * norm(g) + 1e-300)); }
        if (sn < std::sin(want * M_PI / 180)) count[q] = std::min(300.0, 1.3 * count[q]);
      }
      std::vector<Vec3> y(S);
      for (size_t a = 0; a < x.size(); ++a) if (of[a] == int(a) && !fix[a] && !at[a].empty()) {
        double size = 1e9; for (auto [q, k] : at[a]) for (int e : {(k + 1) & 3, (k + 3) & 3}) { const P2& o = x[Q[q].v[e]]; size = std::min(size, std::hypot(o.a - x[a].a, o.b - x[a].b)); }
        for (int s = 0; s < S; ++s) y[s] = X[a * S + s];
        double c0 = cost(int(a), y);
        for (double st : {0.4, 0.1, 0.025}) { bool moved = false;
          for (auto [da, db] : {std::pair{1., 0.}, {-1., 0.}, {0., 1.}, {0., -1.}, {.7, .7}, {-.7, .7}, {.7, -.7}, {-.7, -.7}}) {
            if (line[a] && db != 0) continue;
            const P2 z{x[a].a + da * st * size, std::max(0.0, x[a].b + db * st * size)}; for (int s = 0; s < S; ++s) y[s] = place(z, s);
            const double c1 = cost(int(a), y); if (c1 < c0 - 1e-9) { c0 = c1; x[a] = z; for (int s = 0; s < S; ++s) X[a * S + s] = y[s]; moved = true; }
          }
          if (moved) break; }
      }
    }
    for (size_t q = 0; q < nw; ++q) p.wrap[q] = x[q];
    for (size_t q = nw; q < nc; ++q) p.core[q - nw] = x[of[q]];
    for (size_t q = nc; q < x.size(); ++q) p.ring[q - nc] = x[of[q]];
    // Inside the box, above the tail: filled in from its four sides.
    if (!open) for (int s = s0 + 1; s < s1; ++s) for (int u = u0 + 1; u < u1; ++u) {
      const double f = double(u - u0) / (u1 - u0), g = double(s - s0) / (s1 - s0); auto P = [&](int a, int b) { return pw(p, a, b); };
      const P2 e = mix(P(u0, s), P(u1, s), f), h2 = mix(P(u, s0), P(u, s1), g), c0 = mix(mix(P(u0, s0), P(u1, s0), f), mix(P(u0, s1), P(u1, s1), f), g);
      pw(p, u, s) = {e.a + h2.a - c0.a, e.b + h2.b - c0.b};
    }
    // Smallest angle on each shell, for the log.
    for (int s = 0; s < S; ++s) { double low = 180; P2 where; for (auto& q : Q) for (int k = 0; k < 4; ++k) { const Vec3 f = sub(X[size_t(q.v[(k + 1) & 3]) * S + s], X[size_t(q.v[k]) * S + s]), g = sub(X[size_t(q.v[(k + 3) & 3]) * S + s], X[size_t(q.v[k]) * S + s]); double an = std::atan2(norm(cross(f, g)), dot(f, g)) * 180 / M_PI; an = std::min(an, 180 - an); if (an < low) { low = an; where = x[q.v[k]]; } }
      const Vec3 o = place(where, s); std::printf("  plan on shell %3d: smallest angle %.2f at (%.2f, %.2f), xyz %.3f %.3f %.3f\n", shells[s] + 1, low, where.a, where.b, o.x, o.y, o.z); }
  }
  mutable std::vector<Vec3> normal_; mutable bool turned = false;

  // ---- the body under a point of shell 0 ----
  Vec3 on_body(Vec3 p, bool middle) const {
    if (!middle) return plane.fuselage().project(p).point;
    const Vec3 lo = plane.tail_edge()[1], hi = plane.tail_edge()[0];
    if (p.x > lo.x - 2e-4 && p.z > std::min(lo.z, hi.z) - 1e-9 && p.z < std::max(lo.z, hi.z) + 1e-9) return {lo.x, 0, p.z};
    for (int it = 0; it < 30; ++it) { p = plane.fuselage().project(p).point; if (std::abs(p.y) < 1e-15) break; p.y = 0; }
    p.y = 0; return p;
  }
  double fade(int k) const { const double x = F.d[k] / t.at("FADEB"); return std::exp(-x * x); }

  Plan low, high, far; std::vector<Vec3> moveW, moveC;
  double share(int k) const { return smooth(std::log(std::max(F.d[k], 1e-9) / t.at("D0")) / std::log(t.at("D1") / t.at("D0"))); }
  double beyond(int k) const { return far.wrap.empty() ? 0 : smooth(std::log(std::max(F.d[k], 1e-9) / t.at("D2")) / std::log(t.at("D3") / t.at("D2"))); }
  // Level display: more plans between those two, made for the distances in knot, with a smooth curve through all of them.
  std::vector<Plan> mids; Vec knot;
  P2 between(std::vector<P2> Plan::*part, size_t id, int k) const {
    if (mids.empty()) return mix((low.*part)[id], (high.*part)[id], share(k));
    auto at = [&](int q) -> const P2& { return ((q == 0 ? low : q <= int(mids.size()) ? mids[size_t(q) - 1] : high).*part)[id]; }; const int N = int(knot.size()); const double x = std::log(std::max(F.d[k], 1e-9));
    if (x <= knot[0]) return at(0); if (x >= knot[size_t(N) - 1]) return at(N - 1);
    int q = 0; while (knot[size_t(q) + 1] < x) ++q; const double H = knot[size_t(q) + 1] - knot[size_t(q)], t_ = (x - knot[size_t(q)]) / H;
    auto slope = [&](int e, double P2::*c) { if (e == 0 || e == N - 1) return 0.0; const double h0 = knot[size_t(e)] - knot[size_t(e) - 1], h1 = knot[size_t(e) + 1] - knot[size_t(e)]; return ((at(e).*c - at(e - 1).*c) / h0 * h1 + (at(e + 1).*c - at(e).*c) / h1 * h0) / (h0 + h1); };
    auto val = [&](double P2::*c) { const double y = 1 - t_; return y * y * (1 + 2 * t_) * (at(q).*c) + t_ * t_ * (3 - 2 * t_) * (at(q + 1).*c) + H * t_ * y * (y * slope(q, c) - t_ * slope(q + 1, c)); };
    return {val(&P2::a), std::max(0.0, val(&P2::b))};
  }
  P2 past(const P2& p, const std::vector<P2>& f, size_t id, int k) const { const double x = beyond(k); return x > 0 ? mix(p, f[id], x) : p; }
  P2 wrap_at(int u, int s, int k) const { const size_t id = u + size_t(nu + 1) * s; return past(between(&Plan::wrap, id, k), far.wrap, id, k); }
  std::unique_ptr<Builder> sec;                          // sections and cap of the tail
  Vec3 tail_point(int i, double v) const { return sec->W(i, plane.t.label(std::clamp(v, 0.0, 1.0))); }
  std::vector<P2> trace(double v, int k, P2 q) const { std::vector<P2> r(n); for (int i = 0; i < n; ++i) r[i] = q = F.foot(tail_point(i, v), k, q); return r; }   // tail at v seen on shell k
  void outside() {
    const Size z{T.base, T.p + T.q - T.base / 2, 8, 8, 8, T.nr, T.p / 2, t.at("RIM") / 1.2}; sec = std::make_unique<Builder>(plane, "tail", level, kCrm, &z);
    if (sec->ni - 1 != n) throw std::runtime_error("columns do not match");
    auto shell = [&](double d) { int k = 0; while (k + 1 < NK && F.d[k] < d) ++k; return k; };
    if (t.at("PART") > 0) NK = F.kin + 3;                // nothing beyond the wing-tip shell in trials
    const double x0 = t.at("X0"), x1 = t.at("X1"), z0 = t.at("Z0"), z1 = t.at("Z1");
    auto foot = [&](double x, double z, double a, double b) { const Vec3 p = plane.fuselage().project({x, 0.15, z}).point; const P2 q = F.foot(p, 0, {a * F.n / 120, b * F.nj / 81}); std::printf("  box corner on the body: xyz %.3f %.3f %.3f, a %.2f b %.2f\n", p.x, p.y, p.z, q.a, q.b); return q; };
    const std::array<P2, 4> box{foot(x0, 0.93 + z0, 9, 8), foot(x1, 0.94 + z1, 4, 2), foot(x0, 0.92 - z0, -9, 8), foot(x1, 0.94 - z1, -5, 2)};
    auto line = [&](double x, double sg) { double lo = 0, hi = T.A; for (int it = 0; it < 50; ++it) { const double y = 0.5 * (lo + hi); (F.at(sg * y, 0, 0).x > x ? lo : hi) = y; } return sg * lo; };
    const std::array<double, 4> crown{line(x0 - t.at("XC"), 1), line(x1 - t.at("XD"), 1), line(x0 - t.at("XC"), -1), line(x1 - t.at("XD"), -1)};
    // Where the lines of the kept grid bulge between the corners of the box, its front and back bend with them.
    std::array<double, 2> bend{0, 0};
    if (t.at("BEND") > 0 || (t.at("BEND") < 0 && (level == "fine" || level == "display"))) { const P2 f = foot(x0, 0.925, 0.5, 8), b = foot(x1, 0.937, 0.5, 2.5); bend = {f.b - 0.5 * (box[0].b + box[2].b), b.b - 0.5 * (box[1].b + box[3].b)}; }
    const bool with_far = t.at("FAR") > 0 || (t.at("FAR") < 0 && level == "display");
    sweeps = int(t.at("RELAX")); want = t.at("WANT"); low = plan(box, &crown, t.at("CA0") * F.n / 120, t.at("CA1") * F.n / 120, t.at("CB") * F.nj / 81, with_far ? std::vector<int>{0, shell(0.04), shell(0.09), shell(0.17)} : std::vector<int>{0, shell(0.02), shell(0.06)}, trace(0, 0, {0.5, 3.0 * F.nj / 81}), bend);
    int kt = 0; if (t.at("PART") == 2) high = low; else {  // PART=2: only the body and the layers on it are looked at
    // Around the tip: the box is centred on the tip section.
    const Vec3 le = add(plane.t.section(plane.t.y_tip(), 0), {0, 0, 0}), te = plane.t.section(plane.t.y_tip(), 1);
    P2 a, b; double best = 1e9; for (int k = 0; k < F.kin; ++k) { const P2 q = F.foot(le, k, {2.5 * F.n / 120, 7.5 * F.nj / 81}); const double w = norm(sub(F.at(q.a, q.b, k), le)); if (w < best) { best = w; kt = k; a = q; } }
    b = F.foot(te, kt, a); std::printf("tail tip next to shell %d (%.3g from it), nose at a %.2f b %.2f, trailing edge at a %.2f b %.2f\n", kt + 1, best, a.a, a.b, b.a, b.b);
    const Vec3 ga = sub(F.at(a.a + 0.5, a.b, kt), F.at(a.a - 0.5, a.b, kt)), gb = sub(F.at(a.a, a.b + 0.5, kt), F.at(a.a, a.b - 0.5, kt)); const double za = t.at("ZT") / norm(ga), ba = t.at("XT") / norm(gb);
    const double ca = 0.5 * (a.a + b.a), bf = std::min(a.b + ba, T.B - 0.9), bb = std::max(b.b - ba, 2.0);
    std::printf("  box there: a %.2f +- %.2f, b %.2f to %.2f\n", ca, za, bb, bf);
    if (t.at("WANTH") > 0) want = t.at("WANTH");
    high = plan({P2{ca + za, bf}, P2{ca + za, bb}, P2{ca - za, bf}, P2{ca - za, bb}}, nullptr, t.at("CA2") * F.n / 120, t.at("CA3") * F.n / 120, t.at("CB2") * F.nj / 81, with_far ? std::vector<int>{kt - int(t.at("KM")), kt, kt + 4, kt + 10, F.kin} : std::vector<int>{kt - 6, kt, kt + 4, kt + 10, F.kin, F.nk - 2}, trace(t.at("VH"), kt - 2, b));
    if (with_far && t.at("MIDS") > 0) {                  // each starts from the one below it; the tail is the section that crosses its shell
      const Vec at{0.17, 0.3, 0.52, 0.88, 1.4};      // the gate counts shells up to about 0.16 as near the wall
       for (double d : at) knot.push_back(std::log(d)); want = t.at("WANTM"); sweeps = int(t.at("RELAXM"));
      for (size_t q = 1; q + 1 < at.size(); ++q) {
        const int k = shell(at[q]); double v0 = 0, w0 = 1e9; P2 g{2.5 * F.n / 120, 7 * F.nj / 81.0}, g0 = g; for (int c = 0; c <= 60; ++c) { const Vec3 p = tail_point(n / 2, c / 60.0); g = F.foot(p, k, g); const double w1 = norm(sub(F.at(g.a, g.b, k), p)); if (w1 < w0) { w0 = w1; v0 = c / 60.0; g0 = g; } }
        const double f = (knot[q] - knot[q - 1]) / (knot.back() - knot[q - 1]); const Plan& from = q == 1 ? low : mids.back(); Plan p = from;
        for (auto part : {&Plan::wrap, &Plan::core, &Plan::ring}) for (size_t c = 0; c < (p.*part).size(); ++c) (p.*part)[c] = mix((from.*part)[c], (high.*part)[c], f);
        P2 u_ = g0; const std::vector<P2> tail = [&] { std::vector<P2> r(static_cast<size_t>(n)); for (int i = 0; i < n; ++i) r[size_t((i + n / 2) % n)] = u_ = F.foot(tail_point((i + n / 2) % n, v0), k, u_); return r; }();
        for (int i = 0; i < n; ++i) { const auto [a_, b_] = place(i, T.A + T.B - T.p / 2, T.ahead, T.ahead + T.q); for (int l = 0; l <= NP; ++l) p.ring[size_t(i) + size_t(n) * size_t(l)] = mix(tail[size_t(i)], pw(p, a_, b_), std::pow(double(l) / NP, 1.7)); }
        relax(p, {shell(at[q] * 0.85), k, shell(at[q] * 1.2)}); mids.push_back(std::move(p));
      }
    }
    if (with_far) {
      const double w = t.at("CA4") * F.n / 120, b1 = t.at("CB4") * F.nj / 81, h1 = 0.5 * T.p * t.at("BOX4"); int k5 = F.kin; while (k5 + 1 < F.nk && F.d[k5] < 20) ++k5; std::vector<int> on{F.kin}; for (int k : {k5, F.nk - 2}) if (k > on.back() && k + 1 < F.nk) on.push_back(k);
      open = true; sweeps = 2 * int(t.at("RELAXM")); want = t.at("WANTF"); far = plan({P2{h1, T.B - 1.5}, P2{h1, b1 + 1}, P2{-h1, T.B - 1.5}, P2{-h1, b1 + 1}}, nullptr, w, w, b1, on, high.ring); open = false;
    }
    if (t.at("SHOW") >= 3) {                               // smallest angles of the blended lines, outside the box, shell by shell
      const int A = T.A, B = T.B, u0 = A + B - T.p / 2, u1 = u0 + T.p, s0 = T.ahead, s1 = s0 + T.q; std::printf("blended:");
      for (int k = 0; k < F.nk; k += k < F.kin ? 3 : 1) {
        double low_ = 90; P2 where; auto quad = [&](const std::array<P2, 4>& q) { Vec3 v[4]; for (int r = 0; r < 4; ++r) v[r] = F.at(q[r].a, q[r].b, k); for (int r = 0; r < 4; ++r) { const Vec3 f = sub(v[(r + 1) & 3], v[r]), g_ = sub(v[(r + 3) & 3], v[r]); double x = std::atan2(norm(cross(f, g_)), dot(f, g_)) * 180 / M_PI; x = std::min(x, 180 - x); if (x < low_) { low_ = x; where = q[r]; } } };
        for (int s = 0; s < M; ++s) for (int u = 0; u < nu; ++u) if (k >= T.K1 || s < s0 || s >= s1 || u < u0 || u >= u1) quad({wrap_at(u, s, k), wrap_at(u + 1, s, k), wrap_at(u + 1, s + 1, k), wrap_at(u, s + 1, k)});
        auto co = [&](int x, int r) { const size_t id = x + size_t(2 * A + 1) * r; return past(between(&Plan::core, id, k), far.core, id, k); };
        for (int r = 0; r < B; ++r) for (int x = 0; x < 2 * A; ++x) quad({co(x, r), co(x + 1, r), co(x + 1, r + 1), co(x, r + 1)});
        std::printf(" %d:%.1f(%.0f,%.0f)", k + 1, low_, where.a, where.b);
      }
      std::printf("\n"); return;
    }                       // only the plans
    }
    W.assign(size_t(nu + 1) * (M + 1) * NK, {}); C.assign(size_t(2 * T.A + 1) * (T.B + 1) * NK, {});
    const int A = T.A, B = T.B;
    parallel(M + 1, [&](int s) { for (int u = 0; u <= nu; ++u) {
      const P2 q = low.wrap[u + size_t(nu + 1) * s]; Vec3 o = F.at(q.a, q.b, 0), mv = s ? sub(on_body(o, u == 0 || u == nu), o) : Vec3{};
      for (int k = 0; k < NK; ++k) { const P2 x = wrap_at(u, s, k); w(u, s, k) = s == 0 ? F.node(int(std::lround(x.a)), int(std::lround(x.b)), k) : add(F.at(x.a, x.b, k), mv, fade(k)); }
    } });
    parallel(B + 1, [&](int r) { for (int x = 0; x <= 2 * A; ++x) {
      const P2& l = low.core[x + size_t(2 * A + 1) * r]; Vec3 o = F.at(l.a, l.b, 0), mv = sub(on_body(o, r == 0), o);
      for (int k = 0; k < NK; ++k) { const P2 q = past(between(&Plan::core, x + size_t(2 * A + 1) * r, k), far.core, x + size_t(2 * A + 1) * r, k); c(x, r, k) = add(F.at(q.a, q.b, k), mv, fade(k)); }
    } });
    for (int k = 0; k < NK; ++k) for (int u = 0; u <= nu; ++u) (u <= B ? c(0, u, k) : u <= B + 2 * A ? c(u - B, B, k) : c(2 * A, nu - u, k)) = w(u, M, k);
    if (t.at("SHOW") > 0) { std::ofstream f("plan.txt"); for (int k : {0, shell(0.06), kt, F.kin}) { for (int s = 0; s <= M; ++s) for (int u = 0; u <= nu; ++u) { const Vec3& p = w(u, s, k); f << k << " w " << u << ' ' << s << ' ' << p.x << ' ' << p.y << ' ' << p.z << '\n'; } for (int r = 0; r <= B; ++r) for (int x = 0; x <= 2 * A; ++x) { const Vec3& p = c(x, r, k); f << k << " c " << x << ' ' << r << ' ' << p.x << ' ' << p.y << ' ' << p.z << '\n'; } for (int l = 0; l <= NP; ++l) for (int i = 0; i <= n; ++i) { const size_t id = i % n + size_t(n) * l; const P2 q = between(&Plan::ring, id, k); const Vec3 p = F.at(q.a, q.b, k); f << k << " r " << i << ' ' << l << ' ' << p.x << ' ' << p.y << ' ' << p.z << '\n'; } } }
  }

  // ---- the finger ----
  // A closed skin over the finger: ring (i, row) and top (c, q), joined like blocks 3 and 4 of the wing tip.
  struct Skin { std::vector<Vec3> ring, top; };
  Vec3& sr(std::vector<Vec3>& v, int i, int k) const { return v[(i + n) % n + size_t(n) * k]; }
  Vec3& st(std::vector<Vec3>& v, int x, int q) const { return v[x + size_t(nx + 1) * q]; }
  int rim(int x, int q) const { return q == 0 ? m + x : q == m ? (n - x) % n : x == 0 ? m - q : x == nx ? m + nx + q : -1; }   // column of the ring on the border of the top
  void share_rim(Skin& s) const { for (int q = 0; q <= m; ++q) for (int x = 0; x <= nx; ++x) if (const int i = rim(x, q); i >= 0) st(s.top, x, q) = sr(s.ring, i, T.K1); }
  // Normals averaged over the cells at each node, by angle.
  Skin normals(Skin& s) const {
    Skin r; r.ring.assign(s.ring.size(), {}); r.top.assign(s.top.size(), {});
    auto quad = [&](std::array<Vec3*, 4> x, std::array<Vec3*, 4> y, double sg) { for (int k = 0; k < 4; ++k) { const Vec3 f = sub(*x[(k + 1) & 3], *x[k]), g = sub(*x[(k + 3) & 3], *x[k]), v = cross(f, g); const double l = norm(v); if (l > 0) *y[k] = add(*y[k], v, sg * std::atan2(l, dot(f, g)) / l); } };
    for (int k = 0; k < T.K1; ++k) for (int i = 0; i < n; ++i) quad({&sr(s.ring, i, k), &sr(s.ring, i + 1, k), &sr(s.ring, i + 1, k + 1), &sr(s.ring, i, k + 1)}, {&sr(r.ring, i, k), &sr(r.ring, i + 1, k), &sr(r.ring, i + 1, k + 1), &sr(r.ring, i, k + 1)}, -1);
    for (int q = 0; q < m; ++q) for (int x = 0; x < nx; ++x) {
      auto P = [&](int a, int b) { return &st(s.top, a, b); }; auto R = [&](int a, int b) { const int i = rim(a, b); return i >= 0 ? &sr(r.ring, i, T.K1) : &st(r.top, a, b); };
      quad({P(x, q), P(x + 1, q), P(x + 1, q + 1), P(x, q + 1)}, {R(x, q), R(x + 1, q), R(x + 1, q + 1), R(x, q + 1)}, -top_sign);
    }
    for (auto* v : {&r.ring, &r.top}) for (Vec3& a : *v) if (const double l = norm(a); l > 0) a = add({0, 0, 0}, a, 1 / l);
    share_rim(r); return r;
  }
  double top_sign = 1;
  Skin wall, box; Vec vrow;
  std::vector<P2> root;                                  // place of the root line on shell 0
  std::vector<Vec3> root_move;
  void skins() {
    wall.ring.resize(size_t(n) * (T.K1 + 1)); wall.top.resize(size_t(nx + 1) * (m + 1)); box = wall; root.resize(n); root_move.resize(n);
    std::vector<Builder::Foot> f3, f4; sec->wall_pattern(f3, f4);
    parallel(n, [&](int i) {
      auto P = [&](double v) { return tail_point(i, v); };
      Vec3 p = P(0); root[i] = F.foot(p, 0, {2.0 * F.n / 120, 5.0 * F.nj / 81}); root_move[i] = sub(p, F.at(root[i].a, root[i].b, 0)); sr(wall.ring, i, 0) = p;
      P2 q = root[i]; double v = 0; Vec vs{0};
      for (int k = 1; k <= kc; ++k) {                    // where the tail's line meets shell k
        double dv = 1; for (int it = 0; it < 40 && std::abs(dv) > 1e-14; ++it) {
          const double e = 1e-4; auto E = [&](double a, double b) { return add(F.at(a, b, k), root_move[i], fade(k)); };
          const Vec3 o = E(q.a, q.b), a = add({0, 0, 0}, sub(E(q.a + e, q.b), E(q.a - e, q.b)), 0.5 / e), b = add({0, 0, 0}, sub(E(q.a, q.b + e), E(q.a, q.b - e)), 0.5 / e), s = P(v), d = add({0, 0, 0}, sub(P(v + e), s), -1 / e), r = sub(s, o);
          const double D = dot(cross(a, b), d); const double da = dot(cross(r, b), d) / D, db = dot(cross(a, r), d) / D; dv = dot(cross(a, b), r) / D; q.a += std::clamp(da, -0.5, 0.5); q.b += std::clamp(db, -0.5, 0.5); dv = std::clamp(dv, -0.05, 0.05); v += dv;
        }
        vs.push_back(v); sr(wall.ring, i, k) = P(v);
      }
      const double span = norm(sub(P(1), P(0))); Vec up = vinokur(vs[kc] - vs[kc - 1], t.at("RIM0") / span, 1 - vs[kc], Kr - kc);
      for (int k = kc + 1; k <= Kr; ++k) sr(wall.ring, i, k) = k == Kr ? P(1) : P(vs[kc] + up[k - kc]);
      if (level == "display") {                          // the rows on the tail itself keep the growth limit, so the layers above need no shifts of their own
        Vec all(vs); for (int k = kc + 1; k <= Kr; ++k) all.push_back(k == Kr ? 1 : vs[kc] + up[k - kc]);
        const Vec to = Builder::evened(all, T.K1 / 3 + 2, 0); for (int k = 1; k < Kr; ++k) if (to[k] != all[k]) sr(wall.ring, i, k) = P(to[k]);
      }
      if (i == n / 2) { double big = 0; for (int k = kc; k < Kr; ++k) big = std::max(big, (up[k + 1 - kc] - up[k - kc]) * span); std::printf("tail nose: row %d at %.4f of the span, largest cell along the span %.3f\n", kc + 1, vs[kc], big); }
      for (int q2 = 1; q2 <= T.nr; ++q2) sr(wall.ring, i, Kr + q2) = f3[i + size_t(n + 1) * q2].c;
    });
    for (int q = 0; q <= m; ++q) for (int x = 0; x <= nx; ++x) st(wall.top, x, q) = f4[x + size_t(nx + 1) * q].c;
    share_rim(wall); relax_cap();
    for (auto [name, i] : {std::pair{"lower rear corner", 0}, {"rear middle", n - m / 2}, {"lower mid chord", m + nx / 2}, {"nose", n / 2}}) {   // jumps of the row spacing across the rim
      std::printf("rows at the rim, %s:", name); double worst = 1; int at = 0;
      for (int k = Kr - 3; k < T.K1; ++k) std::printf(" %.1e", norm(sub(sr(wall.ring, i, k + 1), sr(wall.ring, i, k))));
      for (int k = kc; k + 1 < T.K1; ++k) { const double r = norm(sub(sr(wall.ring, i, k + 2), sr(wall.ring, i, k + 1))) / norm(sub(sr(wall.ring, i, k + 1), sr(wall.ring, i, k))); if (std::max(r, 1 / r) > worst) { worst = std::max(r, 1 / r); at = k + 1; } }
      const int c = std::clamp(i <= m ? 0 : i - m, 0, nx); const double in = i == 0 ? 0 : norm(sub(st(wall.top, c, 1), st(wall.top, c, 0))); std::printf("; first inside %.1e; worst jump %.1f at row %d of %d\n", in, worst, at + 1, Kr + 1);
    }
    // The box: i starts at the lower corner behind, goes up, forward over the top, down ahead of the nose and back below.
    const int uc = T.A + T.B, u0 = uc - T.p / 2, s0 = T.ahead, s1 = T.ahead + T.q;
    for (int k = 0; k <= T.K1; ++k) for (int i = 0; i < n; ++i) { const auto [a, b] = place(i, u0, s0, s1); sr(box.ring, i, k) = w(a, b, k); }
    for (int q = 0; q <= m; ++q) for (int x = 0; x <= nx; ++x) st(box.top, x, q) = w(u0 + q, s1 - x, T.K1);
  }
  // The pattern of the wing's cap is too skewed at the nose for this many columns across: ahead of about 60% chord the nodes slide
  // over the cap until the cells are close to rectangles.
  void relax_cap() {
    const double from = t.at("CAPX"); const int R = T.nr, N1 = n * (R + 1); std::vector<Vec3> X(size_t(N1) + size_t(nx + 1) * (m + 1)); std::vector<int> of(X.size()); std::vector<char> fix(X.size(), 1);
    auto a = [&](int i, int r) { return (i + n) % n + n * r; }; auto b = [&](int x, int q) { return N1 + x + (nx + 1) * q; };
    for (int r = 0; r <= R; ++r) for (int i = 0; i < n; ++i) { X[a(i, r)] = sr(wall.ring, i, Kr + r); of[a(i, r)] = a(i, r); const double c = i <= m ? 0 : i <= m + nx ? i - m : i <= 2 * m + nx ? nx : n - i; fix[a(i, r)] = r == 0 || c < from * nx; }
    for (int q = 0; q <= m; ++q) for (int x = 0; x <= nx; ++x) { X[b(x, q)] = st(wall.top, x, q); const int i = rim(x, q); of[b(x, q)] = i >= 0 ? a(i, R) : b(x, q); fix[b(x, q)] = i >= 0 || x < from * nx; }
    std::vector<std::array<int, 4>> Q; for (int r = 0; r < R; ++r) for (int i = 0; i < n; ++i) Q.push_back({a(i, r), a(i, r + 1), a(i + 1, r + 1), a(i + 1, r)});
    const size_t q1 = Q.size(); for (int q = 0; q < m; ++q) for (int x = 0; x < nx; ++x) Q.push_back({of[b(x, q)], of[b(x + 1, q)], of[b(x + 1, q + 1)], of[b(x, q + 1)]});
    std::vector<Vec3> no(X.size()); auto normal = [&](const Vec3& p) { const auto r = plane.tc.project(p); return plane.tc.normal(std::max(r.u, 1e-6), r.v); }; for (size_t c = 0; c < X.size(); ++c) no[c] = normal(X[c]);
    for (int part : {0, 1}) { const size_t s0 = part ? q1 : 0, s1 = part ? Q.size() : q1; double sum = 0; for (size_t c = s0; c < s1; ++c) sum += dot(cross(sub(X[Q[c][1]], X[Q[c][0]]), sub(X[Q[c][3]], X[Q[c][0]])), no[Q[c][0]]) > 0 ? 1 : -1; if (sum < 0) for (size_t c = s0; c < s1; ++c) std::swap(Q[c][1], Q[c][3]); }
    std::vector<std::vector<std::pair<int, int>>> at(X.size()); std::vector<std::array<double, 4>> len(Q.size());
    for (size_t c = 0; c < Q.size(); ++c) for (int k = 0; k < 4; ++k) { at[Q[c][k]].push_back({int(c), k}); len[c][k] = std::log(norm(sub(X[Q[c][(k + 1) & 3]], X[Q[c][k]])) + 1e-12); }
    for (int it = 0; it < 20; ++it) for (int par : {0, 1}) { Vec sum(X.size(), 0), cnt(X.size(), 0); for (size_t c = 0; c < Q.size(); ++c) for (int k : {par, par + 2}) for (int e : {k, (k + 1) & 3}) { sum[Q[c][e]] += len[c][k]; cnt[Q[c][e]] += 1; }
      for (size_t c = 0; c < Q.size(); ++c) for (int k : {par, par + 2}) len[c][k] = 0.5 * (sum[Q[c][k]] / cnt[Q[c][k]] + sum[Q[c][(k + 1) & 3]] / cnt[Q[c][(k + 1) & 3]]); }
    Vec count(Q.size(), 1); double delta = 0.5;
    auto cost = [&](int v, const Vec3& y) { double e = 0; for (auto [c, k] : at[v]) { Vec3 p[4]; for (int r = 0; r < 4; ++r) p[r] = r == k ? y : X[Q[c][r]];
      for (int r : {k, (k + 1) & 3, (k + 3) & 3}) { const Vec3 f = sub(p[(r + 1) & 3], p[r]), g_ = sub(p[(r + 3) & 3], p[r]); const double lf = std::exp(len[c][r]), lg = std::exp(len[c][(r + 3) & 3]), J = dot(cross(f, g_), no[Q[c][r]]) / (lf * lg), H = 0.5 * (J + std::sqrt(J * J + delta * delta)); e += count[c] * ((dot(f, f) / (lf * lf) + dot(g_, g_) / (lg * lg)) / H + 0.5 * (J * J + 1) / H); } } return e; };
    auto low = [&](size_t c) { double w = 1; for (int k = 0; k < 4; ++k) { const Vec3 f = sub(X[Q[c][(k + 1) & 3]], X[Q[c][k]]), g_ = sub(X[Q[c][(k + 3) & 3]], X[Q[c][k]]); w = std::min(w, dot(cross(f, g_), no[Q[c][k]]) / (norm(f) * norm(g_) + 1e-300)); } return w; };
    auto report = [&](const char* w) { double l = 1; Vec3 p; for (size_t c = 0; c < Q.size(); ++c) if (const double x = low(c); x < l) { l = x; p = X[Q[c][0]]; } std::printf("tail cap %s: smallest angle %.1f at %.4f %.4f %.4f\n", w, std::asin(l) * 180 / M_PI, p.x, p.y, p.z); };
    report("as on the wing");
    for (int it = 0; it < 200; ++it) {
      delta = std::max(0.02, 0.5 * std::pow(0.9, it)); if (it > 20 && it % 5 == 0) for (size_t c = 0; c < Q.size(); ++c) if (low(c) < 0.55) count[c] = std::min(100.0, 1.2 * count[c]);
      for (size_t v = 0; v < X.size(); ++v) if (!fix[v] && of[v] == int(v)) {
        double size = 1e9; for (auto [c, k] : at[v]) for (int e : {(k + 1) & 3, (k + 3) & 3}) size = std::min(size, norm(sub(X[Q[c][e]], X[v])));
        Vec3 e1 = unit(cross(no[v], std::abs(no[v].x) < 0.7 ? Vec3{1, 0, 0} : Vec3{0, 1, 0})), e2 = cross(no[v], e1); double c0 = cost(int(v), X[v]);
        for (double sz : {0.4, 0.1, 0.025}) { Vec3 best = X[v]; double cb = c0; for (int d = 0; d < 8; ++d) { const Vec3 y = add(add(X[v], e1, sz * size * std::cos(d * M_PI / 4)), e2, sz * size * std::sin(d * M_PI / 4)); if (const double c = cost(int(v), y); c < cb - 1e-9) { cb = c; best = y; } }
          if (cb < c0) { const Vec3 y = plane.tc.project(best).point; if (cost(int(v), y) < c0) { X[v] = y; no[v] = normal(y); } break; } }
      }
    }
    report("relaxed");
    for (int r = 1; r <= R; ++r) for (int i = 0; i < n; ++i) sr(wall.ring, i, Kr + r) = X[a(i, r)];
    for (int q = 0; q <= m; ++q) for (int x = 0; x <= nx; ++x) st(wall.top, x, q) = X[of[b(x, q)]];
  }
  std::pair<int, int> place(int i, int u0, int s0, int s1) const { return i <= m ? std::pair{u0 + m - i, s1} : i <= m + nx ? std::pair{u0, s1 - (i - m)} : i <= 2 * m + nx ? std::pair{u0 + i - m - nx, s0} : std::pair{u0 + m, s0 + i - 2 * m - nx}; }

  // Spacing on a line of length D: from h with ratio G up to the edge of the layer near the wall, then as needed to fill D.
  Vec spread(double D) const {
    const int L = T.L; const double G = t.at("G"), edge = t.at("EDGE"); Vec s(L + 1);
    if (geometric_ratio(h, D, L) <= G) return geometric(h, D, L);
    int e = 0; double x = 0, c = h; while (x + c < edge && e < L - 6) { x += c; ++e; s[e] = x; c *= G; }
    double lo = 0.5, hi = 4; for (int it = 0; it < 100; ++it) { const double r = 0.5 * (lo + hi); double y = x, q = c / G; for (int l = e; l < L; ++l) { q *= std::pow(r, std::min(1.0, (l - e + 1) / 4.0)) * std::pow(G, 1 - std::min(1.0, (l - e + 1) / 4.0)); y += q; } (y < D ? lo : hi) = r; }
    double q = c / G; for (int l = e; l < L; ++l) { q *= std::pow(lo, std::min(1.0, (l - e + 1) / 4.0)) * std::pow(G, 1 - std::min(1.0, (l - e + 1) / 4.0)); x += q; s[l + 1] = x; }
    for (int l = e + 1; l <= L; ++l) s[l] *= 1.0; s[L] = D; return s;
  }
  std::vector<Vec3> R1, R2;                              // finger nodes (i, l, k) and (x, l, q)
  Vec3& r1(int i, int l, int k) { return R1[(i + n) % n + size_t(n) * (l + size_t(T.L + 1) * k)]; }
  Vec3& r2(int x, int l, int q) { return R2[x + size_t(nx + 1) * (l + size_t(T.L + 1) * q)]; }
  // Level display: evens out the mesh round the tail on the body itself, beyond the thin layers, because the later repair leaves
  // walls alone. Nodes slide over the body until the cells are close to rectangles; the shells above take over the shifts.
  void relax_root(std::vector<Vec3>& slide) {
    const int L = T.L, from = int(t.at("ROOTL")); auto id = [&](int i, int l) { return size_t((i + n) % n) + size_t(n) * size_t(l); };
    std::vector<Vec3> X(size_t(n) * (L + 1)), no(X.size()); std::vector<Surface3::Projection> at(X.size());
    for (int l = 0; l <= L; ++l) for (int i = 0; i < n; ++i) { X[id(i, l)] = r1(i, l, 0); at[id(i, l)] = plane.fuselage().project(X[id(i, l)]); no[id(i, l)] = plane.fuselage().normal(at[id(i, l)].u, at[id(i, l)].v); }
    std::vector<Vec3> old = X; auto corner = [&](int i, int l, int e) { return id(i + (e == 1 || e == 2), l + (e >= 2)); };        // corners of cell (i, l) in turn
    std::vector<std::array<double, 4>> len(size_t(n) * L); for (int l = 0; l < L; ++l) for (int i = 0; i < n; ++i) for (int e = 0; e < 4; ++e) len[id(i, l)][size_t(e)] = std::log(norm(sub(X[corner(i, l, (e + 1) & 3)], X[corner(i, l, e)])) + 1e-12);
    for (int it = 0; it < 6; ++it) { auto now = len; for (int l = 0; l < L; ++l) for (int i = 0; i < n; ++i) for (int e : {0, 2}) { const auto &p = now[id(i - 1, l)], &q = now[id(i, l)], &r = now[id(i + 1, l)]; len[id(i, l)][size_t(e)] = (p[size_t(e)] + 2 * q[size_t(e)] + r[size_t(e)]) / 4; len[id(i, l)][size_t(e) + 1] = (p[size_t(e) + 1] + 2 * q[size_t(e) + 1] + r[size_t(e) + 1]) / 4; } }
    double turn = 0; for (int i = 0; i < n; ++i) turn += dot(cross(sub(X[id(i + 1, 0)], X[id(i, 0)]), sub(X[id(i, 1)], X[id(i, 0)])), no[id(i, 0)]); const double sg = turn > 0 ? 1 : -1;
    Vec count(size_t(n) * L, 1); double delta = 0.5;
    auto sine = [&](int i, int l, int e, const Vec3* y, size_t v) { auto P = [&](int r) -> const Vec3& { const size_t q = corner(i, l, r & 3); return y && q == v ? *y : X[q]; }; const Vec3 f = sub(P(e + 1), P(e)), g_ = sub(P(e + 3), P(e)); return std::array<double, 3>{sg * dot(cross(f, g_), no[corner(i, l, e)]), dot(f, f), dot(g_, g_)}; };
    auto cost = [&](int i, int l, const Vec3& y) { double c = 0; const size_t v = id(i, l); for (int a : {-1, 0}) for (int b : {-1, 0}) for (int e = 0; e < 4; ++e) {
      const size_t q = id(i + a, l + b); const double lf = std::exp(len[q][size_t(e)]), lg = std::exp(len[q][size_t((e + 3) & 3)]); const auto z = sine(i + a, l + b, e, &y, v); const double J = z[0] / (lf * lg), H = 0.5 * (J + std::sqrt(J * J + delta * delta)); c += count[q] * ((z[1] / (lf * lf) + z[2] / (lg * lg)) / H + 0.5 * (J * J + 1) / H); } return c; };
    auto low = [&](int i, int l) { double w = 1; for (int e = 0; e < 4; ++e) { const auto z = sine(i, l, e, nullptr, 0); w = std::min(w, z[0] / std::sqrt(z[1] * z[2] + 1e-300)); } return w; };
    auto report = [&](const char* w) { double a = 1; int bi = 0, bl = 0; for (int l = 0; l < L; ++l) for (int i = 0; i < n; ++i) if (const double x = low(i, l); x < a) { a = x; bi = i; bl = l; } std::printf("mesh round the root %s: smallest angle %.1f at column %d layer %d\n", w, std::asin(a) * 180 / M_PI, bi + 1, bl + 1); };
    report("from the plan");
    for (int it = 0; it < int(t.at("ROOT")); ++it) {
      delta = std::max(0.02, 0.5 * std::pow(0.9, it)); if (it > 10 && it % 5 == 0) for (int l = 0; l < L; ++l) for (int i = 0; i < n; ++i) if (low(i, l) < std::sin(t.at("ROOTW") * M_PI / 180)) count[id(i, l)] = std::min(100.0, 1.3 * count[id(i, l)]);
      for (int l = from; l < L; ++l) for (int i = 0; i < n; ++i) {
        const size_t v = id(i, l); double size = 1e9; for (size_t e : {id(i - 1, l), id(i + 1, l), id(i, l - 1), id(i, l + 1)}) size = std::min(size, norm(sub(X[e], X[v])));
        const Vec3 e1 = unit(sub(X[id(i, l + 1)], X[v])), e2 = unit(cross(no[v], e1)); const double c0 = cost(i, l, X[v]);
        for (double sz : {0.4, 0.1, 0.025}) { Vec3 best = X[v]; double cb = c0; for (int d = 0; d < 8; ++d) { const Vec3 y = add(add(X[v], e1, sz * size * std::cos(d * M_PI / 4)), e2, sz * size * std::sin(d * M_PI / 4)); if (const double c = cost(i, l, y); c < cb - 1e-9) { cb = c; best = y; } }
          if (cb < c0) { const auto r = plane.fuselage().project(best); if (cost(i, l, r.point) < c0) { X[v] = r.point; no[v] = plane.fuselage().normal(r.u, r.v); } break; } }
      }
    }
    report("evened"); for (int l = from; l < L; ++l) for (int i = 0; i < n; ++i) { slide[id(i, l)] = add(slide[id(i, l)], sub(X[id(i, l)], old[id(i, l)])); r1(i, l, 0) = X[id(i, l)]; }
  }
  void finger() {
    const int L = T.L, K1 = T.K1; R1.resize(size_t(n) * (L + 1) * (K1 + 1)); R2.resize(size_t(nx + 1) * (L + 1) * (m + 1));
    { const Vec3 a = st(wall.top, nx / 2, m / 2), v = cross(sub(st(wall.top, nx / 2 + 1, m / 2), a), sub(st(wall.top, nx / 2, m / 2 + 1), a)); top_sign = v.y > 0 ? -1 : 1; }
    { const Vec3 v = cross(sub(sr(wall.ring, m + nx / 2 + 1, Kr / 2), sr(wall.ring, m + nx / 2, Kr / 2)), sub(sr(wall.ring, m + nx / 2, Kr / 2 + 1), sr(wall.ring, m + nx / 2, Kr / 2))); if (v.z > 0) throw std::runtime_error("ring runs the wrong way"); }
    const Skin Nw = normals(wall), Nb = normals(box);
    double rmax = 0;
    auto line = [&](const Vec3& a, const Vec3& b, const Vec3& na, const Vec3& nb, const std::function<void(int, const Vec3&, double)>& put) {
      const double D = norm(sub(b, a)); const double ca = t.at("TA"), cb = t.at("TB");
      auto H = [&](double x) { const double y = 1 - x; return add(add(add(add({0, 0, 0}, a, y * y * (1 + 2 * x)), b, x * x * (3 - 2 * x)), na, ca * D * x * y * y), nb, -cb * D * x * x * y); };
      const int Q = 400; Vec s(Q + 1); Vec3 last = a; auto par = [](double x) { return x * x; };
      for (int q = 1; q <= Q; ++q) { const Vec3 p = H(par(double(q) / Q)); s[q] = s[q - 1] + norm(sub(p, last)); last = p; }
      const Vec sp = spread(s[Q]);
      for (int l = 0, q = 0; l <= L; ++l) { while (q + 2 <= Q && s[q + 1] < sp[l]) ++q;
        double x = l == 0 ? 0 : par((q + std::clamp((sp[l] - s[q]) / (s[q + 1] - s[q]), 0.0, 1.0)) / Q); if (sp[l] < s[1]) x = sp[l] / s[1] * par(1.0 / Q);
        put(l, l == 0 ? a : l == L ? b : H(x), x); }
    };
    std::vector<Vec3> slide(size_t(n) * (L + 1));
    for (int k = 0; k <= (t.at("PART") == 2 ? int(t.at("LAYERS")) : K1); ++k) { if (k == 1 && t.at("ROOT") > 0) relax_root(slide); parallel(n, [&](int i) {
      const double on = 1 - smooth((F.d[k] - 0.02) / 0.15); Vec3 a = sr(wall.ring, i, k), b = sr(box.ring, i, k), na = Nw.ring[i + size_t(n) * (k == 0 && level == "display" ? 1 : k)], nb = Nb.ring[i + size_t(n) * k];
      if (on > 0) for (auto [x, y] : {std::pair{&na, &a}, {&nb, &b}}) {              // on the body and in its layer the lines stay in the shells
        const P2 q = F.foot(*y, k, x == &na ? root[i] : wrap_at(place(i, T.A + T.B - T.p / 2, T.ahead, T.ahead + T.q).first, place(i, T.A + T.B - T.p / 2, T.ahead, T.ahead + T.q).second, k)); const double e = 1e-3;
        const Vec3 v = unit(cross(sub(F.at(q.a + e, q.b, k), F.at(q.a - e, q.b, k)), sub(F.at(q.a, q.b + e, k), F.at(q.a, q.b - e, k)))); *x = unit(add(*x, v, -on * dot(*x, v)));
      }
      std::vector<Vec3> flat;                            // the same line on shell k, from the plan; its tail end where the row meets the tail
      if (on > 0) {
        P2 pt[NP + 1]; for (int l = 0; l <= NP; ++l) pt[l] = between(&Plan::ring, i + size_t(n) * l, k);
        const P2 ga = k ? F.foot(add(a, root_move[i], -fade(k)), k, pt[0]) : root[i]; const Vec3 gap = sub(a, add(F.at(ga.a, ga.b, k), root_move[i], fade(k)));
        const P2 end{ga.a - pt[0].a, ga.b - pt[0].b};
        auto G = [&](double x) { const double y = x * NP; const int l = std::min(int(y), NP - 1); const double f = y - l; auto P = [&](int q) { return q < 0 ? P2{3 * pt[0].a - 3 * pt[1].a + pt[2].a, 3 * pt[0].b - 3 * pt[1].b + pt[2].b} : q > NP ? P2{2 * pt[NP].a - pt[NP - 1].a, 2 * pt[NP].b - pt[NP - 1].b} : pt[q]; };
          const P2 p0 = P(l - 1), p1 = P(l), p2 = P(l + 1), p3 = P(l + 2); auto c = [f](double u, double v, double w, double z) { return v + 0.5 * f * (w - u + f * (2 * u - 5 * v + 4 * w - z + f * (3 * (v - w) + z - u))); };
          const double e = (1 - x) * (1 - x) * (1 + 2 * x); return P2{c(p0.a, p1.a, p2.a, p3.a) + e * end.a, std::max(0.0, c(p0.b, p1.b, p2.b, p3.b) + e * end.b)}; };
        const int Q = 300; Vec s(Q + 1); Vec3 last{}; for (int q = 0; q <= Q; ++q) { const P2 g = G(double(q) / Q); const Vec3 p = F.at(g.a, g.b, k); s[q] = q ? s[q - 1] + norm(sub(p, last)) : 0; last = p; }
        const Vec sp = spread(s[Q]); flat.resize(size_t(L) + 1);
        for (int l = 0, q = 0; l <= L; ++l) {
          while (q + 2 <= Q && s[q + 1] < sp[l]) ++q;
          const double x = l == L ? 1 : (q + std::clamp((sp[l] - s[q]) / (s[q + 1] - s[q]), 0.0, 1.0)) / Q; const P2 g = G(x); const size_t id = i + size_t(n) * l; Vec3 y = F.at(g.a, g.b, k);
          if (l && l < L) {                              // it leaves the tail along the wall normal, at the edges of the base halfway between both
            const double r = sp[l] / (i <= m ? t.at("SQUARE") : 5e-4), f = level == "display" ? (r < 30 ? std::exp(-r) : 0) : r < 6 ? std::exp(-r * r) : 0; if (f > 0) { const Vec3 o = add(add({0, 0, 0}, a, 1), k ? slide[size_t(i)] : root_move[i], k ? -fade(k) : -1); y = add(y, sub(add(sub(o, k ? gap : Vec3{}), na, sp[l]), y), f); }
          }
          if (k == 0) { const Vec3 z = l == 0 ? a : l == L ? b : plane.fuselage().project(add(y, root_move[i], 1 - x)).point; slide[id] = sub(z, y); y = z; } else y = add(add(y, slide[id], fade(k)), gap, (1 - x) * (1 - x) * (1 + 2 * x));
          flat[size_t(l)] = l == 0 ? a : l == L ? b : y;
        }
      }
      line(a, b, na, nb, [&](int l, const Vec3& p, double) { r1(i, l, k) = on > 0 ? add(p, sub(flat[size_t(l)], p), on) : p; });
    }); }
    if (t.at("PART") == 2) return;
    parallel(m + 1, [&](int q) { for (int x = 0; x <= nx; ++x) { const size_t id = x + size_t(nx + 1) * q; line(wall.top[id], box.top[id], Nw.top[id], Nb.top[id], [&](int l, const Vec3& p, double) { const int i = rim(x, q); r2(x, l, q) = i >= 0 ? r1(i, l, K1) : p; }); } });
    (void)rmax;
  }

  // ---- blocks ----
  Grid g; std::map<std::pair<int, int>, std::string> walls;   // (block, face) -> name
  void assemble() {
    g = Grid{}; g.case_name = level == "display" ? "crm_wbt_display" : "crm_wbt"; g.level = level; g.first_cell = h; const int A = T.A, B = T.B, N = F.n, kin = F.kin, ko = NK - 1 - kin, u0 = A + B - T.p / 2, u1 = u0 + T.p, s0 = T.ahead, s1 = s0 + T.q;
    auto cut = [&](const Block& Q, int i0, int ni_, int j0, int j1) { Block R(ni_, j1 - j0 + 1, Q.nk); for (int k = 0; k < Q.nk; ++k) for (int j = j0; j <= j1; ++j) for (int i = 0; i < ni_; ++i) R.at(i, j - j0, k) = Q.at((i0 + i) % N, j, k); return R; };
    const int j1 = F.nj - 1 - B;
    walls[{0, JMIN}] = "wing"; walls[{0, KMIN}] = "fuselage"; g.blocks.push_back(cut(old.blocks[0], 0, N + 1, 0, j1)); g.blocks.push_back(cut(old.blocks[1], 0, N + 1, 0, j1));
    walls[{2, JMIN}] = walls[{3, JMIN}] = "wing_tip"; g.blocks.push_back(old.blocks[2]); g.blocks.push_back(old.blocks[3]);
    const int nb = N - 2 * A + 1; walls[{4, KMIN}] = "fuselage"; g.blocks.push_back(cut(old.blocks[0], F.mid + A, nb, j1, F.nj - 1)); g.blocks.push_back(cut(old.blocks[1], F.mid + A, nb, j1, F.nj - 1));
    // Pieces of the wrap: u down, layer aft, k outward; u is reversed so that the blocks are right-handed.
    auto piece = [&](int ua, int ub, int sa, int sb, int ka, int kb, bool wallk) { Block R(ub - ua + 1, sb - sa + 1, kb - ka + 1); for (int k = ka; k <= kb; ++k) for (int s = sa; s <= sb; ++s) for (int u = ua; u <= ub; ++u) R.at(ub - u, s - sa, k - ka) = w(u, s, k); if (wallk) walls[{int(g.blocks.size()), KMIN}] = "fuselage"; g.blocks.push_back(std::move(R)); };
    piece(0, u0, 0, M, 0, kin, true); piece(0, u0, 0, M, kin, NK - 1, false); piece(u1, nu, 0, M, 0, kin, true); piece(u1, nu, 0, M, kin, NK - 1, false);
    piece(u0, u1, 0, s0, 0, kin, true); piece(u0, u1, s1, M, 0, kin, true); piece(u0, u1, s0, s1, T.K1, kin, false); piece(u0, u1, 0, M, kin, NK - 1, false);
    for (int part : {0, 1}) { const int ka = part ? kin : 0, kb = part ? NK - 1 : kin; Block R(2 * A + 1, B + 1, kb - ka + 1); for (int k = ka; k <= kb; ++k) for (int r = 0; r <= B; ++r) for (int x = 0; x <= 2 * A; ++x) R.at(2 * A - x, B - r, k - ka) = c(x, r, k); if (!part) walls[{int(g.blocks.size()), KMIN}] = "fuselage"; g.blocks.push_back(std::move(R)); }
    f1 = int(g.blocks.size()); walls[{f1, JMIN}] = "tail"; walls[{f1, KMIN}] = "fuselage"; walls[{f1 + 1, JMIN}] = "tail_tip";
    Block X(n + 1, T.L + 1, T.K1 + 1), Y(nx + 1, T.L + 1, m + 1); for (int k = 0; k <= T.K1; ++k) for (int l = 0; l <= T.L; ++l) for (int i = 0; i <= n; ++i) X.at(i, l, k) = r1(i, l, k);
    for (int q = 0; q <= m; ++q) for (int l = 0; l <= T.L; ++l) for (int x = 0; x <= nx; ++x) Y.at(x, l, q) = r2(x, l, q);
    g.blocks.push_back(std::move(X)); g.blocks.push_back(std::move(Y)); (void)ko;
    if (g.cells() >= (level == "display" ? kMostDisplay : kMostCells)) throw std::runtime_error("over the cell limit: " + std::to_string(g.cells()));
  }
  int f1 = 0;

  // Repair by optimisation: first the whole finger beyond the thin layers with some rings of cells around it, then poor cells one by one.
  // Nodes shared with the kept grid, on walls and on the symmetry plane stay.
  void mend() {
    Grid h2; auto take = [&] { h2.blocks.clear(); for (size_t b = 6; b < g.blocks.size(); ++b) h2.blocks.push_back(std::move(g.blocks[b])); }; auto give = [&] { for (size_t b = 0; b < h2.blocks.size(); ++b) g.blocks[b + 6] = std::move(h2.blocks[b]); level_out(); report_time("growth"); }; take();
    const int a = f1 - 6, from = int(t.at("FROM")); auto par = [](int c, const std::function<void(int)>& f) { parallel(c, f); };
    auto held = [](int, int, int, int) { return false; };
    if (t.at("ROUNDS") > 0) {
      Mender all(h2, par, [&](int b, int, int j, int) { return b >= a && j >= from ? 0.45 : -1.0; }, held);
      Mender::Options o; o.all = true; o.rings = int(t.at("RINGS")); o.rounds = int(t.at("ROUNDS")); o.keep = t.at("KEEP"); o.push = 1.08; o.most = 100; all.run(o); report_time("fitted");
    }
    give();
    if (t.at("ROWS") > 0) { even_rows(g.blocks[f1], Kr - 17, 1, 0.01, 0.1, t.at("ROWS"), par); report_time("rows"); }
    for (int it = 0; it < int(t.at("TURNS")); ++it) {
      take();
      Mender last(h2, par, [&](int b, int, int j, int k) { const bool near = b < a ? k <= F.kin / 3 && (b == 0 || b == 2 || b == 4 || b == 5 || b == 8) : j < T.L / 3 + 1 || (b == a && k < T.K1 / 3 + 1); return b == 1 || b == 3 || b == 7 || b == 9 || (b < a && b != 6 && k > T.K1 + 6) || (b == 6 && k > 6) ? -1.0 : near ? 0.36 : 0.2; }, held, true);
      Mender::Options o; o.rings = 3; o.rounds = 60; o.keep = 0.3; o.push = 1.1; o.most = 300; const int left = last.run(o); report_time("poor cells"); give(); if (left == -1) break;
    }
  }
  // Growth: nodes of the lines leaving a wall move along them where the growth is over the limit.
  void level_out() {
    Block &X = g.blocks[f1], &Y = g.blocks[f1 + 1]; const int L = T.L, near = L / 3 + 2; const double reach = t.at("EDGE");
    // Lines from the body through the wrap and the core, and what the finger shares with them.
    struct Less { bool operator()(const Vec3& a, const Vec3& b) const { return a.x != b.x ? a.x < b.x : a.y != b.y ? a.y < b.y : a.z < b.z; } }; std::map<Vec3, Vec3, Less> moved;
    auto up = [&](Block& B, int i, int j, int top, int rows) {
      double w = 0; for (int k = 1; k <= rows; ++k) { const double a = norm(sub(B.at(i, j, k), B.at(i, j, k - 1))), c = norm(sub(B.at(i, j, k + 1), B.at(i, j, k))); w = std::max({w, a / c, c / a}); }
      if (w < 1.195) return; std::vector<Vec3> old; for (int k = 0; k < top; ++k) old.push_back(B.at(i, j, k));
      Builder::even_line(rows, top, 0, [&](int k) -> Vec3& { return B.at(i, j, k); }); for (int k = 0; k < top; ++k) if (norm(sub(old[k], B.at(i, j, k))) > 0) moved[old[k]] = B.at(i, j, k);
    };
    for (int b : {6, 8, 10, 11, 14}) { Block& B = g.blocks[b]; for (int j = b == 6 || b == 8 || b == 10 ? 1 : 0; j < B.nj; ++j) for (int i = 0; i < B.ni; ++i) up(B, i, j, B.nk, F.kin / 3 + 2); }
    for (int b : {6, 8, 10, 11, 12, 14, f1, f1 + 1}) for (Vec3& p : g.blocks[b].p) if (auto it = moved.find(p); it != moved.end()) p = it->second;
    parallel(n, [&](int i) {
      Builder::even_line(near, L + 1, reach, [&](int l) -> Vec3& { return X.at(i, l, 0); });
      for (int k = 1; k <= T.K1; ++k) Builder::even_line(near, L + 1, reach, [&](int l) -> Vec3& { return X.at(i, l, k); });
      for (int l = 1; l < L; ++l) { const Vec3 p = X.at(i, l, 0), v = sub(plane.fuselage().project(p).point, p); for (int k = 0; k <= T.K1; ++k) X.at(i, l, k) = add(X.at(i, l, k), v, fade(k)); }
    });
    parallel(n, [&](int i) { for (int l = 1; l < L; ++l) { double w = 0; const int rows = T.K1 / 3 + 2; for (int k = 1; k <= rows; ++k) { const double a = norm(sub(X.at(i, l, k), X.at(i, l, k - 1))), c = norm(sub(X.at(i, l, k + 1), X.at(i, l, k))); w = std::max({w, a / c, c / a}); } if (w > 1.195) Builder::even_line(rows, T.K1 + 1, 0, [&](int k) -> Vec3& { return X.at(i, l, k); }); } });
    parallel(m + 1, [&](int q) { for (int x = 0; x <= nx; ++x) if (rim(x, q) < 0) Builder::even_line(near, L + 1, reach, [&](int l) -> Vec3& { return Y.at(x, l, q); }); });
    for (int l = 0; l <= L; ++l) { for (int k = 0; k <= T.K1; ++k) X.at(n, l, k) = X.at(0, l, k); for (int q = 0; q <= m; ++q) for (int x = 0; x <= nx; ++x) if (const int i = rim(x, q); i >= 0) Y.at(x, l, q) = X.at(i, l, T.K1); }
  }
  std::chrono::steady_clock::time_point begun = std::chrono::steady_clock::now();
  void report_time(const char* w) const { std::printf("-- %s, %.1f s\n", w, std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count()); std::fflush(stdout); }

  // Joins found from the points: every cell face on the outside of a block is matched with its twin, and neighbouring matches that
  // run alike are gathered into rectangles. What has no twin is wall, symmetry plane or far field.
  void patches() {
    struct Key { std::array<double, 12> v; bool operator<(const Key& o) const { return v < o.v; } };
    struct At { int b, f, p, q; };
    auto dims = [&](int b, int f) { const Block& B = g.blocks[b]; const int d[3] = {B.ni, B.nj, B.nk}, a = f <= 2 ? 0 : f <= 4 ? 1 : 2; return std::pair{d[a] - 1, d[(a + 1) % 3] - 1}; };
    auto P = [&](int b, int f, int p, int q) -> const Vec3& { return on(g, {b + 1, f, 1, 1 << 20, 1, 1 << 20}, p, q); };
    std::map<Key, std::vector<At>> twin;
    for (int b = 0; b < int(g.blocks.size()); ++b) for (int f = 1; f <= 6; ++f) { auto [n1, n2] = dims(b, f); for (int q = 0; q < n2; ++q) for (int p = 0; p < n1; ++p) {
      std::array<std::array<double, 3>, 4> c; int z = 0; for (int e : {0, 1}) for (int r : {0, 1}) { const Vec3& x = P(b, f, p + r, q + e); c[z++] = {x.x + 0.0, x.y + 0.0, x.z + 0.0}; } std::sort(c.begin(), c.end()); Key k; for (int e = 0; e < 12; ++e) k.v[e] = c[e / 3][e % 3]; twin[k].push_back({b, f, p, q}); } }
    struct Mark { std::string type, wall; int b2 = -1, f2 = 0, p2 = 0, q2 = 0; bool done = false; };
    std::map<std::pair<int, int>, std::vector<Mark>> face; for (int b = 0; b < int(g.blocks.size()); ++b) for (int f = 1; f <= 6; ++f) { auto [n1, n2] = dims(b, f); face[{b, f}].resize(size_t(n1) * n2); }
    auto mark = [&](const At& a) -> Mark& { return face[{a.b, a.f}][a.p + size_t(dims(a.b, a.f).first) * a.q]; };
    for (auto& [k, v] : twin) {
      if (v.size() > 2) throw std::runtime_error("a cell face appears more than twice");
      if (v.size() == 2) for (int s : {0, 1}) { Mark& x = mark(v[s]); x.type = "ONE_TO_ONE"; x.b2 = v[1 - s].b; x.f2 = v[1 - s].f; x.p2 = v[1 - s].p; x.q2 = v[1 - s].q; }
      else { const At& a = v[0]; Mark& x = mark(a); const bool flat = P(a.b, a.f, a.p, a.q).y == 0 && P(a.b, a.f, a.p + 1, a.q + 1).y == 0 && P(a.b, a.f, a.p + 1, a.q).y == 0; auto it = walls.find({a.b, a.f});
        if (it != walls.end()) { x.type = "WALL"; x.wall = it->second; if (a.b == f1 && a.f == JMIN && a.p >= Kr) x.wall = "tail_tip"; } else if (flat) x.type = "Symmetry-Y"; else { if (norm(P(a.b, a.f, a.p, a.q)) < 50) throw std::runtime_error("open cell face in block " + std::to_string(a.b + 1) + " face " + std::to_string(a.f)); x.type = "FARFIELD"; } }
    }
    for (auto& [key, F2] : face) {
      const auto [b, f] = key; const int n1 = dims(b, f).first, n2 = dims(b, f).second; auto M = [&](int p, int q) -> Mark& { return F2[p + size_t(n1) * q]; };
      for (int q = 0; q < n2; ++q) for (int p = 0; p < n1; ++p) {
        Mark& o = M(p, q); if (o.done) continue;
        const bool join = o.type == "ONE_TO_ONE"; int dp[2] = {0, 0}, dq[2] = {0, 0}; bool kp = false, kq = false;     // step of the twin per step in p and in q
        auto like = [&](int a, int c) { const Mark& x = M(a, c); if (x.done || x.type != o.type || x.wall != o.wall || x.b2 != o.b2 || x.f2 != o.f2) return false; return !join || (x.p2 == o.p2 + (a - p) * dp[0] + (c - q) * dq[0] && x.q2 == o.q2 + (a - p) * dp[1] + (c - q) * dq[1]); };
        auto step = [&](int a, int c, int* d) { if (a >= n1 || c >= n2) return false; const Mark& x = M(a, c); if (x.done || x.b2 != o.b2 || x.f2 != o.f2 || std::abs(x.p2 - o.p2) + std::abs(x.q2 - o.q2) != 1) return false; d[0] = x.p2 - o.p2; d[1] = x.q2 - o.q2; return true; };
        if (join) { kp = step(p + 1, q, dp); kq = step(p, q + 1, dq); (void)kp; (void)kq; }
        int e1 = p + 1; while (e1 < n1 && like(e1, q)) ++e1;
        int e2 = q + 1; for (; e2 < n2; ++e2) { bool ok = true; for (int a = p; a < e1 && ok; ++a) ok = like(a, e2); if (!ok) break; }
        for (int c = q; c < e2; ++c) for (int a = p; a < e1; ++a) { M(a, c).done = true; if (join) face[{o.b2, o.f2}][M(a, c).p2 + size_t(dims(o.b2, o.f2).first) * M(a, c).q2].done = true; }
        Side s{b + 1, f, p + 1, e1 + 1, q + 1, e2 + 1};
        if (!join) { g.patches.push_back({o.type, s, {}, false, o.wall}); continue; }
        if (e1 - p < 2 || e2 - q < 2) throw std::runtime_error("join only one cell wide");
        const bool swap = dp[1] != 0; auto range = [](int from, int d, int len) { return d > 0 ? std::pair{from + 1, from + len + 1} : std::pair{from + 2, from + 2 - len}; };
        auto [a1, a2] = range(o.p2, swap ? dq[0] : dp[0], swap ? e2 - q : e1 - p); auto [b1, b2] = range(o.q2, swap ? dp[1] : dq[1], swap ? e1 - p : e2 - q);
        g.patches.push_back({"ONE_TO_ONE", s, {o.b2 + 1, o.f2, a1, a2, b1, b2}, swap, ""});
      }
    }
  }
};

const Tune kTailTune = {
  {"K1", 0}, {"L", 0}, {"NR", 0}, {"P", 0}, {"Q", 0}, {"A", 0}, {"B", 0},     // other cell numbers than the table's
  {"X0", 7.92}, {"X1", 0}, {"Z0", 0.11}, {"Z1", 0.08}, {"BEND", -1}, {"XC", 0.05}, {"XD", 0.05},                      // sides of the box on the body: x ahead and behind, half heights there
  {"XT", 0.35}, {"ZT", 0.45},                                                 // its distance from the tail at the tip, along the chord and across
  {"CA0", 0}, {"CA1", 0}, {"CB", 1.3}, {"CA2", 7}, {"CA3", 5}, {"CB2", 2.0},  // core on the body and farther out: half width at the symmetry plane and in front, depth, in cells of coarse
  {"FA", 0.25}, {"FB", 0.8}, {"D0", 0.04}, {"D1", 1.0}, {"EVENS", 3}, {"RELAX", 300}, {"WANT", 0}, {"WANTH", 0}, {"SHIFT", 0}, {"ROOT", 0}, {"ROOTL", 24}, {"ROOTW", 30}, {"LAYERS", 30}, {"ROWS", 0}, {"KM", 6}, {"MIDS", 1}, {"WANTM", 22}, {"RELAXM", 100}, {"FAR", -1}, {"D2", 4.2}, {"D3", 40}, {"CA4", 7}, {"CB4", 5}, {"BOX4", 1}, {"WANTF", 25}, {"SQUARE", 1.5e-3}, {"VH", 0.85}, {"CAPX", 0.45}, {"FADEB", 0.3},
  {"SPLIT", 0.02}, {"RIM", 0}, {"RIM0", 0}, {"G", 1.18}, {"EDGE", 0.01}, {"TA", 0.45}, {"TB", 0.0}, {"SHOW", 0}, {"PART", 0},
  {"MEND", 1}, {"FROM", 10}, {"RINGS", 2}, {"ROUNDS", 60}, {"KEEP", 1.0}, {"TURNS", 0},  // repair
};
// Level display has other values for some of them.
const std::pair<const char*, double> kDisplayTune[] = {{"ROWS", 0.4}, {"SHIFT", -1}, {"KM", 2}, {"ZT", 0.8}, {"XT", 0.55}, {"ROOT", 80}};
}  // namespace

int main(int argc, char** argv) try {
  if (argc < 5) { std::cerr << "usage: gentail3d crm_wbt <coarse|medium|fine|display> <grids root> <folder of the wing-body grid> [NAME=value ...]\n"; return 2; }
  if (std::string(argv[1]) != "crm_wbt") throw std::runtime_error("only crm_wbt");
  Tune t = kTailTune; if (std::string(argv[2]) == "display") for (auto [name, v] : kDisplayTune) t.at(name) = v;
  for (int a = 5; a < argc; ++a) { const std::string w = argv[a]; const size_t e = w.find('='); if (e == w.npos || !t.count(w.substr(0, e))) throw std::runtime_error("no setting " + w); t[w.substr(0, e)] = std::stod(w.substr(e + 1)); }
  const auto t0 = std::chrono::steady_clock::now(); auto clock = [&](const char* what) { std::printf("-- %s, %.1f s\n", what, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout); };
  Tail b(argv[2], argv[4], t); clock("read"); b.outside(); clock("patch"); if (t.at("SHOW") == 1 || t.at("SHOW") == 3) return 0;
  b.skins(); clock("skins"); if (t.at("SHOW") == 2) return 0; b.finger(); clock("finger");
  if (t.at("PART") == 2) {                               // trial: the lowest layers of the ring round the tail's root
    Grid q; q.case_name = "crm_wbt_root"; q.level = argv[2]; q.first_cell = b.h; const int K = int(t.at("LAYERS")); Block X(b.n + 1, b.T.L + 1, K + 1);
    for (int k = 0; k <= K; ++k) for (int l = 0; l <= b.T.L; ++l) for (int i = 0; i <= b.n; ++i) X.at(i, l, k) = b.r1(i, l, k);
    q.blocks.push_back(std::move(X)); q.patches.push_back({"WALL", Side{1, KMIN, 1, b.n + 1, 1, b.T.L + 1}, {}, false, "fuselage"}); q.patches.push_back({"WALL", Side{1, JMIN, 1, K + 1, 1, b.n + 1}, {}, false, "tail"});
    clock(write_grid(q, argv[3]).c_str()); return 0;
  }
  b.assemble(); if (t.at("MEND") > 0) b.mend();
  if (t.at("PART") > 0) {                                // trial: the new blocks alone, up to the tip shell, with their walls but without joins
    Grid q; q.case_name = "crm_wbt_part"; q.level = argv[2]; q.first_cell = b.h; for (size_t k = 6; k < b.g.blocks.size(); ++k) q.blocks.push_back(std::move(b.g.blocks[k]));
    for (auto& [at, name] : b.walls) if (at.first >= 6) { const Block& B = q.blocks[size_t(at.first) - 6]; q.patches.push_back({"WALL", at.second == KMIN ? Side{at.first - 5, KMIN, 1, B.ni, 1, B.nj} : Side{at.first - 5, JMIN, 1, B.nk, 1, B.ni}, {}, false, name}); }
    std::printf("new blocks only: %lld cells\n", (long long)q.cells()); clock(write_grid(q, argv[3]).c_str()); return 0;
  }
  b.patches(); clock("blocks");
  if (std::string(argv[2]) == "display") { touch_up(b.g); clock("last touch"); }
  std::printf("%lld cells in %zu blocks, %zu patches\n", (long long)b.g.cells(), b.g.blocks.size(), b.g.patches.size());
  check_patches(b.g); const std::string dir = write_grid(b.g, argv[3]); clock(dir.c_str());
} catch (const std::exception& e) { std::cerr << "gentail3d: " << e.what() << '\n'; return 1; }
