// Reads model/shapes/NAME.bsp (format: model/export.py) and evaluates it in double.
// Same calls as PLAN.md section 5.3. Header only, C++17. Evaluation is thread-safe.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace shape {

using Vec3 = std::array<double, 3>;
inline Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline double dot(const Vec3& a, const Vec3& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

constexpr int kMaxDegree = 15;

struct Basis {
  int p = 0, n = 0;            // degree, number of control points
  std::vector<double> k;       // n + p + 1 knots
  double lo() const { return k[p]; }
  double hi() const { return k[n]; }
  // Parameter t in [0,1]. Fills N[0..p] and dN/dt; returns the first control index.
  int eval(double t, double* N, double* D) const {
    t = std::min(1.0, std::max(0.0, t));
    const double range = hi() - lo();
    const double u = t >= 1.0 ? hi() : lo() + t*range;
    int s = int(std::upper_bound(k.begin() + p, k.begin() + n + 1, u) - k.begin()) - 1;
    if (s >= n) { s = n - 1; while (s > p && k[s] == k[s+1]) --s; }
    double left[kMaxDegree+1], right[kMaxDegree+1], low[kMaxDegree+1] = {0};
    N[0] = 1.0;
    for (int j = 1; j <= p; ++j) {
      if (j == p) std::copy(N, N + p, low);          // degree p-1 values
      left[j] = u - k[s+1-j];
      right[j] = k[s+j] - u;
      double saved = 0.0;
      for (int r = 0; r < j; ++r) {
        const double q = N[r] / (right[r+1] + left[j-r]);
        N[r] = saved + right[r+1]*q;
        saved = left[j-r]*q;
      }
      N[j] = saved;
    }
    for (int r = 0; r <= p; ++r) {
      double d = 0.0;
      if (r > 0) { const double h = k[s+r] - k[s-p+r]; if (h > 0) d += low[r-1]/h; }
      if (r < p) { const double h = k[s+r+1] - k[s-p+r+1]; if (h > 0) d -= low[r]/h; }
      D[r] = p*d*range;
    }
    return s - p;
  }
};

struct Curve {
  Basis b;
  std::vector<std::array<double, 4>> c;              // x y z w
  Vec3 point(double t, Vec3* deriv = nullptr) const {
    double N[kMaxDegree+1], D[kMaxDegree+1];
    const int i0 = b.eval(t, N, D);
    double h[4] = {0}, d[4] = {0};
    for (int i = 0; i <= b.p; ++i) {
      const auto& q = c[i0+i];
      for (int m = 0; m < 4; ++m) {
        const double a = m < 3 ? q[m]*q[3] : q[3];
        h[m] += N[i]*a;
        d[m] += D[i]*a;
      }
    }
    Vec3 r{h[0]/h[3], h[1]/h[3], h[2]/h[3]};
    if (deriv) for (int m = 0; m < 3; ++m) (*deriv)[m] = (d[m] - d[3]*r[m])/h[3];
    return r;
  }
};

struct Projection { double u, v; Vec3 point; double distance; };

struct Surface {
  Basis bu, bv;
  bool flip = false;
  std::vector<std::array<double, 4>> c;              // [iu*nv + iv]

  Vec3 point(double u, double v, Vec3* su = nullptr, Vec3* sv = nullptr) const {
    double Nu[kMaxDegree+1], Du[kMaxDegree+1], Nv[kMaxDegree+1], Dv[kMaxDegree+1];
    const int i0 = bu.eval(u, Nu, Du), j0 = bv.eval(v, Nv, Dv);
    double h[4] = {0}, a[4] = {0}, b[4] = {0};
    for (int i = 0; i <= bu.p; ++i)
      for (int j = 0; j <= bv.p; ++j) {
        const auto& q = c[size_t(i0+i)*bv.n + j0 + j];
        const double n0 = Nu[i]*Nv[j], n1 = Du[i]*Nv[j], n2 = Nu[i]*Dv[j];
        for (int m = 0; m < 4; ++m) {
          const double w = m < 3 ? q[m]*q[3] : q[3];
          h[m] += n0*w; a[m] += n1*w; b[m] += n2*w;
        }
      }
    Vec3 r{h[0]/h[3], h[1]/h[3], h[2]/h[3]};
    if (su) for (int m = 0; m < 3; ++m) (*su)[m] = (a[m] - a[3]*r[m])/h[3];
    if (sv) for (int m = 0; m < 3; ++m) (*sv)[m] = (b[m] - b[3]*r[m])/h[3];
    return r;
  }

  Vec3 normal(double u, double v) const {            // unit, into the air
    for (double e : {0.0, 1e-9, 1e-7, 1e-5, 1e-3}) { // step off a collapsed edge
      Vec3 su, sv;
      point(u + e*(0.5-u), v + e*(0.5-v), &su, &sv);
      Vec3 n = cross(su, sv);
      const double m = std::sqrt(dot(n, n));
      if (m > 1e-12*std::max({dot(su, su), dot(sv, sv), 1e-300})) {
        const double s = (flip ? -1.0 : 1.0)/m;
        return {n[0]*s, n[1]*s, n[2]*s};
      }
    }
    throw std::runtime_error("shape: no normal");
  }

  // Nearest point. Pass a guess (for example the neighbouring point's u, v) for speed;
  // without one, samples of the whole surface are searched first.
  // limit: give up and return distance 1e300 if the surface is surely farther than this.
  Projection project(const Vec3& p, double limit = 1e300) const {
    // Start from up to 4 nearest samples in different places: the nearest sample may lie on the
    // other side of a thin edge.
    double s0[4];
    int sid[4] = {-1, -1, -1, -1};
    std::fill(s0, s0+4, 1e300);
    // Blocks of samples by distance to their boxes; most are skipped.
    int first = -1;
    double low = 1e300;
    for (size_t b = 0; b < blocks.size(); ++b) {
      const double d = blocks[b].far2(p);
      if (d < low) { low = d; first = int(b); }
    }
    const double lim = limit + reach;
    if (limit < 1e299 && low > lim*lim) return {0, 0, {}, 1e300};
    auto scan = [&](const Block& b) {
      for (int i : b.ids) {
        const Vec3 r = sub(seeds[i].point, p);
        const double d = dot(r, r);
        if (d >= s0[3]) continue;
        int m = 0;
        bool skip = false;
        for (; m < 4 && sid[m] >= 0 && s0[m] <= d; ++m) skip = skip || close(sid[m], i);
        if (skip) continue;
        int last = m;                                // drop a farther one of the same place
        while (last < 3 && sid[last] >= 0 && !close(sid[last], i)) ++last;
        for (int q = last; q > m; --q) { s0[q] = s0[q-1]; sid[q] = sid[q-1]; }
        s0[m] = d; sid[m] = i;
      }
    };
    if (first >= 0) scan(blocks[first]);
    for (size_t b = 0; b < blocks.size(); ++b) {
      if (int(b) == first) continue;
      const double r = std::sqrt(s0[0]) + blocks[b].reach;
      if (blocks[b].far2(p) < r*r) scan(blocks[b]);
    }
    Projection best{0, 0, {}, 1e300};
    const double far = std::sqrt(s0[0]) + reach;
    for (int m = 0; m < 4 && sid[m] >= 0 && s0[m] <= far*far; ++m) {
      const Projection r = project(p, seeds[sid[m]].u, seeds[sid[m]].v);
      if (r.distance < best.distance) best = r;
    }
    // At an edge that is folded onto itself or to a point the search can stick: start around it.
    const double near = 1e-2, at[4] = {best.u, 1 - best.u, best.v, 1 - best.v};
    for (int e = 0; e < 4; ++e) {
      if (!folded[e] || at[e] > near || best.distance < 1e-14) continue;
      for (double in : {1e-4, 3e-3})
        for (int m = 0; m <= 8; ++m) {
          const double t = m/8.0, w = e % 2 ? 1 - in : in;
          const Projection r = e < 2 ? project(p, w, t) : project(p, t, w);
          if (r.distance < best.distance) best = r;
        }
    }
    return best;
  }

  Projection project(const Vec3& p, double u, double v) const {
    Vec3 su, sv, q = point(u, v, &su, &sv);
    double d2 = dot(sub(q, p), sub(q, p)), last = 1e300;
    for (int it = 0; it < 200; ++it) {
      const Vec3 r = sub(p, q);
      double a = dot(su, su), b = dot(su, sv), g = dot(sv, sv);
      const double f = dot(su, r), h = dot(sv, r);
      if (it >= 4) {                                 // slow: add the curvature (Newton's method)
        const double e = 1e-6, x = u > 0.5 ? -e : e, y = v > 0.5 ? -e : e;
        Vec3 uu, uv, vu, vv;
        point(u + x, v, &uu, &uv);
        point(u, v + y, &vu, &vv);
        const double a2 = a - dot(sub(uu, su), r)/x, g2 = g - dot(sub(vv, sv), r)/y;
        const double b2 = b - 0.5*(dot(sub(uv, sv), r)/x + dot(sub(vu, su), r)/y);
        if (a2 > 1e-3*a && g2 > 1e-3*g && a2*g2 - b2*b2 > 1e-6*a2*g2) { a = a2; b = b2; g = g2; }
      }
      const bool fu = (u <= 0 && f <= 0) || (u >= 1 && f >= 0) || a == 0;
      const bool fv = (v <= 0 && h <= 0) || (v >= 1 && h >= 0) || g == 0;
      if (fu && fv) break;
      const double det = a*g - b*b;
      double du, dv;
      if (fu) { du = 0; dv = h/g; }
      else if (fv || det <= 1e-14*a*g) { du = f/a; dv = 0; }
      else { du = (f*g - h*b)/det; dv = (h*a - f*b)/det; }
      bool moved = false;
      for (double step = 1; step > 1e-10; step *= 0.5) {
        const double un = std::clamp(u + step*du, 0.0, 1.0), vn = std::clamp(v + step*dv, 0.0, 1.0);
        Vec3 au, av;
        const Vec3 qn = point(un, vn, &au, &av), e = sub(qn, q);
        const double dn = dot(sub(qn, p), sub(qn, p)), size = std::sqrt(dot(e, e));
        // Close to the answer the distance is flat to rounding: go on while the steps shrink.
        const bool flat = step == 1 && dn <= d2*(1 + 1e-14) && size < 0.9*last;
        if (dn < d2 || flat) {
          moved = size > 1e-14 && (dn < d2*(1 - 1e-14) || size < 0.99*last);
          u = un; v = vn; q = qn; d2 = dn; su = au; sv = av; last = size;
          break;
        }
      }
      if (!moved) break;
    }
    return {u, v, q, std::sqrt(d2)};
  }

  struct Seed { double u, v; Vec3 point; };
  struct Block {
    Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    std::vector<int> ids;
    double reach = 0;                                // longest diagonal of its cells
    double far2(const Vec3& p) const {               // squared distance to the box
      double s = 0;
      for (int m = 0; m < 3; ++m) {
        const double d = std::max({lo[m] - p[m], p[m] - hi[m], 0.0});
        s += d*d;
      }
      return s;
    }
  };
  std::vector<Seed> seeds;                           // nsv per u line
  std::vector<Block> blocks;
  int nsv = 0;
  bool folded[4] = {false, false, false, false};     // edges u = 0, u = 1, v = 0, v = 1
  bool close(int a, int b) const {                   // samples in the same place
    return std::abs(a/nsv - b/nsv) <= 6 && std::abs(a%nsv - b%nsv) <= 6;
  }
  double reach = 0;                                  // the surface stays this close to its samples
  void make_seeds() {                                // samples in every knot span, thinned to 200 lines
    auto params = [](const Basis& b) {
      std::vector<double> t;
      const int per = std::max(4, 48/std::max(1, b.n - b.p));
      for (int i = b.p; i < b.n; ++i)
        if (b.k[i+1] > b.k[i])
          for (int m = 0; m < per; ++m)
            t.push_back((b.k[i] + (b.k[i+1]-b.k[i])*m/per - b.lo())/(b.hi()-b.lo()));
      t.push_back(1.0);
      if (t.size() > 201) {
        std::vector<double> s;
        for (int m = 0; m <= 200; ++m) s.push_back(t[(t.size() - 1)*m/200]);
        t = s;
      }
      return t;
    };
    const auto us = params(bu), vs = params(bv);
    nsv = int(vs.size());
    seeds.clear();
    blocks.clear();
    for (double u : us) for (double v : vs) seeds.push_back({u, v, point(u, v)});
    const int nu = int(us.size());
    for (int e = 0; e < 4; ++e) {
      folded[e] = true;
      for (int m = 1; m < 8; ++m) {
        const double t = m/16.0, w = e % 2;
        const Vec3 a = sub(e < 2 ? point(w, t) : point(t, w), e < 2 ? point(w, 1-t) : point(1-t, w));
        folded[e] = folded[e] && dot(a, a) < 1e-20;
      }
    }
    for (int i0 = 0; i0 < nu; i0 += 8)
      for (int j0 = 0; j0 < nsv; j0 += 8) {
        Block b;
        for (int i = i0; i < std::min(nu, i0+8); ++i)
          for (int j = j0; j < std::min(nsv, j0+8); ++j) {
            const int id = i*nsv + j;
            b.ids.push_back(id);
            for (int m = 0; m < 3; ++m) {
              b.lo[m] = std::min(b.lo[m], seeds[id].point[m]);
              b.hi[m] = std::max(b.hi[m], seeds[id].point[m]);
            }
          }
        blocks.push_back(std::move(b));
      }
    for (int i = 0; i + 1 < nu; ++i)
      for (int j = 0; j + 1 < nsv; ++j) {
        const Vec3 a = sub(seeds[(i+1)*nsv+j+1].point, seeds[i*nsv+j].point);
        const Vec3 b = sub(seeds[(i+1)*nsv+j].point, seeds[i*nsv+j+1].point);
        Block& q = blocks[size_t(i/8)*((nsv + 7)/8) + j/8];
        q.reach = std::max({q.reach, std::sqrt(dot(a, a)), std::sqrt(dot(b, b))});
        reach = std::max(reach, q.reach);
      }
  }
};

// Patches that together form one body, for example "fuselage". Const and thread-safe.
struct Group {
  std::vector<const Surface*> patches;               // owned by the Geometry
  std::vector<std::string> names;
  struct Projection { int patch; double u, v; Vec3 point; double distance; };
  Vec3 point(int patch, double u, double v) const { return patches[patch]->point(u, v); }
  Vec3 normal(int patch, double u, double v) const { return patches[patch]->normal(u, v); }
  // Nearest point over all patches. A guess (patch, u, v) speeds it up and never changes the result
  // unless two places are equally near.
  Projection project(const Vec3& p) const { return search(p, {-1, 0, 0, {}, 1e300}); }
  Projection project(const Vec3& p, int patch, double u, double v) const {
    const auto r = patches[patch]->project(p, u, v);
    return search(p, {patch, r.u, r.v, r.point, r.distance});
  }
 private:
  Projection search(const Vec3& p, Projection best) const {
    int order[64];
    double low[64];
    const int n = int(patches.size());
    for (int i = 0; i < n; ++i) {                    // nearest boxes first
      double d = 1e300;
      for (const auto& b : patches[i]->blocks) d = std::min(d, b.far2(p));
      d = std::sqrt(d);
      int m = i;
      while (m > 0 && low[m-1] > d) { low[m] = low[m-1]; order[m] = order[m-1]; --m; }
      low[m] = d; order[m] = i;
    }
    for (int m = 0; m < n; ++m) {
      const Surface& s = *patches[order[m]];
      if (low[m] - s.reach > best.distance) continue;
      const auto r = s.project(p, best.distance);
      if (r.distance < best.distance) best = {order[m], r.u, r.v, r.point, r.distance};
    }
    return best;
  }
};

struct Geometry {
  std::string name;
  std::map<std::string, Curve> curves, edges;
  std::map<std::string, Surface> surfaces;
  // on[edge][surface].point(t) = {u, v, 0}: the edge's place on that surface.
  std::map<std::string, std::map<std::string, Curve>> on;
  std::map<std::string, Group> groups;               // points into surfaces: move, do not copy
  Geometry() = default;
  Geometry(Geometry&&) = default;
  Geometry& operator=(Geometry&&) = default;
};

inline Geometry load(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("shape: cannot open " + path);
  auto bad = [&](const char* m) { return std::runtime_error("shape: " + path + ": " + m); };
  std::string word, name;
  int version = 0;
  Geometry g;
  if (!(in >> word >> version >> g.name) || word != "bsp" || version != 1) throw bad("bad header");
  auto size_ok = [](int p, int n) { return p >= 1 && p <= kMaxDegree && n > p && n < 1000000; };
  auto knots = [&](Basis& b) {
    b.k.resize(b.n + b.p + 1);
    for (double& x : b.k) if (!(in >> x)) throw bad("bad knots");
    for (size_t i = 1; i < b.k.size(); ++i) if (b.k[i] < b.k[i-1]) throw bad("knots decrease");
    if (!(b.hi() > b.lo())) throw bad("empty knot range");
  };
  auto points = [&](std::vector<std::array<double, 4>>& c, size_t n) {
    c.resize(n);
    for (auto& q : c) for (double& x : q) if (!(in >> x)) throw bad("bad control point");
  };
  while (in >> word) {
    if (word == "end") return g;
    if (word == "curve" || word == "edge" || word == "on") {
      Curve c;
      std::string edge;
      if (word == "on") in >> edge;
      if (!(in >> name >> c.b.p >> c.b.n) || !size_ok(c.b.p, c.b.n)) throw bad("bad curve size");
      knots(c.b);
      points(c.c, c.b.n);
      if (word == "on") g.on[edge][name] = std::move(c);
      else (word == "curve" ? g.curves : g.edges)[name] = std::move(c);
    } else if (word == "surface") {
      Surface s;
      if (!(in >> name >> s.bu.p >> s.bv.p >> s.bu.n >> s.bv.n >> s.flip) ||
          !size_ok(s.bu.p, s.bu.n) || !size_ok(s.bv.p, s.bv.n)) throw bad("bad surface size");
      knots(s.bu);
      knots(s.bv);
      points(s.c, size_t(s.bu.n)*s.bv.n);
      s.make_seeds();
      g.surfaces[name] = std::move(s);
    } else if (word == "group") {
      int n = 0;
      if (!(in >> name >> n) || n < 1 || n > 64) throw bad("bad group");
      Group q;
      for (int i = 0; i < n; ++i) {
        if (!(in >> word) || !g.surfaces.count(word)) throw bad("group names an unknown surface");
        q.names.push_back(word);
        q.patches.push_back(&g.surfaces.at(word));
      }
      g.groups[name] = std::move(q);
    } else {
      throw bad("unknown record");
    }
  }
  throw bad("no end record");
}

}  // namespace shape
