// Isothermal characteristic outlet. See METHOD.md for the wave equations,
// transverse approximation, low-frequency pressure control and its limitations.
#pragma once
#include "lattice.h"
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace les {

class RadiationOutlet {
  static constexpr double c = 0.57735026918962576451;  // lattice sound speed
  static constexpr double sigma = 0.25;
  struct State {
    double q;  // c log(rho/rho_ref)
    V u;
  };
  const int ny, nz;
  const Index plane;
  const double mach, relaxation;
  // Disposable scratch. All time history lives in the committed populations.
  std::vector<State> a, b;

  State normal(Macro face, Macro inner) const {
    const V u = face.u;
    const double q = c*std::log(face.rho);
    // Isothermal invariants u_x +/- q. The outgoing wave uses the last
    // interior site's old state. The incoming one weakly restores p_infinity.
    const double plus = (u.x+c)*((inner.u.x-u.x)+(c*std::log(inner.rho)-q));
    const double minus = relaxation*c*((face.rho-1.)/face.rho);
    const double transport = std::max(0.,u.x);
    return {q+0.5*(plus-minus), {u.x+0.5*(plus+minus),
            u.y+transport*(inner.u.y-u.y), u.z+transport*(inner.u.z-u.z)}};
  }

  // One characteristic upwind increment parallel to the outlet. Propagate
  // both transverse acoustic waves and upwind the other two velocities.
  template<bool y> static State tangent(State lo, State s, State hi) {
    const double v = y ? s.u.y : s.u.z;
    const double vl = y ? lo.u.y : lo.u.z;
    const double vh = y ? hi.u.y : hi.u.z;
    const double plus = (v+c)*((vl-v)+(lo.q-s.q));
    const double minus = (c-v)*((vh-v)-(hi.q-s.q));
    V du = ((v>0. ? lo.u : hi.u)-s.u)*std::abs(v);
    (y ? du.y : du.z) = 0.5*(plus+minus);
    return {0.5*(plus-minus),du};
  }

  void transverse(const State* in, State* out) const {
    for (int y=0; y<ny; ++y) {
      const Index row = Index(y)*nz;
      const Index lo = y==0 ? plane-nz : row-nz;
      const Index hi = y+1==ny ? 0 : row+nz;
      for (int z=0; z<nz; ++z) {
        const State s = in[row+z];
        const State dy = tangent<true>(in[lo+z],s,in[hi+z]);
        const State dz = tangent<false>(in[row+(z==0?nz-1:z-1)],s,in[row+(z+1==nz?0:z+1)]);
        // Two half steps keep the sum of the transverse Courant numbers
        // below one. Retain the full outgoing transverse correction and a
        // Mach fraction of the incoming one (Wissocq et al., eq. 30).
        const double dq = 0.5*(dy.q+dz.q);
        V du = (dy.u+dz.u)*0.5;
        const double correction = 0.5*(1.-mach)*(du.x-dq);
        du.x -= correction;
        out[row+z] = {s.q+dq+correction, s.u+du};
      }
    }
  }

 public:
  RadiationOutlet(bool enabled, int nx, int ny_, int nz_, double mean_speed)
    : ny(ny_), nz(nz_), plane(enabled?Index(ny)*nz:0),
      mach(mean_speed/c), relaxation(sigma*(1.-mach*mach)*c/(nx-1)),
      a(plane), b(plane) {}

  bool enabled() const { return plane!=0; }

  // The face state depends only on committed populations. A closure
  // requiring velocity gradients can use it before the inner collision.
  void propagate(const double* current, Index n, V* velocity=nullptr) {
    for (Index i=0; i<plane; ++i) {
      const Index site = n-plane+i;
      a[i] = normal(macro(current,n,site),macro(current,n,site-plane));
    }
    transverse(a.data(),b.data());
    transverse(b.data(),a.data());
    if (velocity)
      for (Index i=0; i<plane; ++i) velocity[n-plane+i] = a[i].u;
  }

  void reconstruct(double* candidate, Index n, bool recursive) const {
    for (Index i=0; i<plane; ++i) {
      const Index site = n-plane+i, inner = site-plane;
      const Macro face{std::exp(a[i].q/c),a[i].u};
      if (!valid(face.rho,face.u))
        throw std::runtime_error("radiation outlet outside low-Mach limits");
      // Keep the adjacent post-collision, regularized non-equilibrium stress.
      const auto [r,u] = macro(candidate,n,inner);
      for (int k=0; k<Q; ++k)
        candidate[k*n+site] = candidate[k*n+inner] +
            (equilibrium(k,face.rho,face.u)-equilibrium(k,r,u));
      if (recursive)
        third_change(candidate+inner,n,{r,u},face).add(candidate+site,n);
      candidate[Q*n+site] = candidate[Q*n+inner];
    }
  }

  void update(const double* current, double* candidate, Index n, bool recursive) {
    propagate(current,n);
    reconstruct(candidate,n,recursive);
  }
};

}  // namespace les
