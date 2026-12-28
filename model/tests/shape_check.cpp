// For a .bsp file: every "on" record must lead to its edge; prints the largest miss and,
// for each surface, sample points "name u v x y z nx ny nz".
#include <cstdio>
#include "../shape.hpp"
int main(int, char** a) {
  const auto g = shape::load(a[1]);
  double worst = 0;
  for (const auto& [edge, places] : g.on)
    for (const auto& [surface, uv] : places)
      for (int i = 0; i <= 200; ++i) {
        const auto w = uv.point(i/200.0), q = g.surfaces.at(surface).point(w[0], w[1]);
        const auto e = shape::sub(q, g.edges.at(edge).point(i/200.0));
        worst = std::max(worst, std::sqrt(shape::dot(e, e)));
      }
  std::printf("miss %.3e\n", worst);
  for (const auto& [name, s] : g.surfaces)
    for (int i = 0; i <= 12; ++i)
      for (int j = 0; j <= 12; ++j) {
        const double u = i/12.0, v = j/12.0;
        const auto p = s.point(u, v), n = s.normal(u, v);
        std::printf("%s %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", name.c_str(), u, v, p[0],
                    p[1], p[2], n[0], n[1], n[2]);
      }
}
