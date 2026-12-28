// Prints points, normals and projection distances of surface "wing", for test_export.py.
#include <cstdio>
#include "../shape.hpp"
int main(int, char** a) {
  const auto g = shape::load(a[1]);
  const auto& s = g.surfaces.at("wing");
  for (int i = 0; i <= 20; ++i)
    for (int j = 0; j <= 20; ++j) {
      const double u = i/20.0, v = j/20.0;
      const auto p = s.point(u, v), n = s.normal(u, v);
      const shape::Vec3 q{p[0]+1e-3*n[0], p[1]+1e-3*n[1], p[2]+1e-3*n[2]};
      std::printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", u, v, p[0], p[1],
                  p[2], n[0], n[1], n[2], s.project(q).distance, s.project(q, u, v).distance);
    }
}
