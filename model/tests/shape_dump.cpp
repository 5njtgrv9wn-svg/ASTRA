// Prints u, point, normal and a projection of an offset point, for test_export.py.
#include <cstdio>
#include "../shape.hpp"
int main(int, char** a) {
  auto g = shape::load(a[1]);
  const auto& s = g.surfaces.at("airfoil");
  const auto& c = g.curves.at("airfoil");
  for (const auto& [edge, places] : g.on)
    for (const auto& [surface, uv] : places)
      for (int i = 0; i <= 10; ++i) {
        const auto w = uv.point(i/10.0), q = g.surfaces.at(surface).point(w[0], w[1]);
        const auto e = shape::sub(q, g.edges.at(edge).point(i/10.0));
        if (std::sqrt(shape::dot(e, e)) > 1e-14) { std::puts("edge mismatch"); return 1; }
      }
  if (g.on.size() != 3) return 1;
  for (int i = 0; i <= 1000; ++i) {
    const double u = i/1000.0;
    auto p = s.point(u, 0.3), n = s.normal(u, 0.3), q = c.point(u);
    auto r = s.project({p[0]+1e-3*n[0], p[1]+1e-3*n[1], p[2]+1e-3*n[2]});
    std::printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                u, p[0], p[1], p[2], n[0], n[1], n[2], r.distance, q[0], q[2]);
  }
}
