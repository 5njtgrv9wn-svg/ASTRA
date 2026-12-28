// For .bsp files: points on each surface, many near its edges, must be found again without a
// starting guess. Prints "misses worst" over all surfaces. Limit 1e-9, but 1e-6 on the
// CRM fairing: NASA's patch folds over itself by about 5e-7 at the wing's trailing-edge corner, so
// the search can settle on the other layer there.
#include <cstdio>
#include <random>
#include "../shape.hpp"
int main(int count, char** a) {
  int bad = 0;
  double worst = 0;
  for (int k = 1; k < count; ++k) {
    const auto g = shape::load(a[k]);
    for (const auto& [name, s] : g.surfaces) {
      const double limit = name == "fuselage_fairing" ? 1e-6 : 1e-9;
      std::mt19937 r(7);
      std::uniform_real_distribution<double> U(0, 1);
      for (int i = 0; i < 6000; ++i) {
        double u = i % 2 ? U(r) : std::pow(10, -7*U(r));
        const double v = U(r);
        if (i % 4 == 2) u = 1 - u;
        const double d = s.project(s.point(u, v)).distance;
        if (d > limit) { ++bad; std::fprintf(stderr, "%s u %g v %g miss %g\n", name.c_str(), u, v, d); }
        worst = std::max(worst, d);
      }
    }
  }
  std::printf("%d %.3e\n", bad, worst);
}
