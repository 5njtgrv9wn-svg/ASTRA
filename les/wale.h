// Wall-adapting local eddy viscosity. The D3Q19 lattice spacing and time step
// are both one here. See WALE.md for SI scaling and wall stencils.
#pragma once
#include "lattice.h"

namespace les::wale {

// Columns of the velocity gradient G are x, y and z. Nicoud & Ducros
// (1999), eq. 13, uses the symmetric trace-free part of the MATRIX
// product G G. Neither G^T G nor a componentwise square has this property.
inline double viscosity(V x, V y, V z, double cw2) {
  const auto square = [](double a) { return a*a; };
  const auto norm = [&](V a, V b, V c, double mean) {
    return square(a.x-mean)+square(b.y-mean)+square(c.z-mean)
           +.5*(square(a.y+b.x)+square(a.z+c.x)+square(b.z+c.y));
  };
  const auto multiply = [&](V a) { return x*a.x + y*a.y + z*a.z; };
  const V a=multiply(x), b=multiply(y), c=multiply(z);
  const double sd2 = norm(a,b,c,(a.x+b.y+c.z)/3.);
  if (sd2==0.) return 0.;  // constant velocity and simple shear included
  const double sd = std::sqrt(sd2);
  const double ratio = norm(x,y,z,0.)/sd;
  // Divide numerator and denominator by (Sd:Sd)^(5/4). No dimensional
  // epsilon, viscosity floor, wall distance or tunable damping length.
  return cw2*std::sqrt(sd)/(1.+ratio*ratio*std::sqrt(ratio));
}

// First pass of a uniform pull. Only first moments are needed here. The
// stress used by collision still comes from the unmodified incoming PDFs.
inline V velocity(const Incoming& a, int i, int zm, int zp) {
  const auto pull = [&](int k) {
    const int z = dir[k][2];
    return a.p[k][z>0 ? zm : z<0 ? zp : i];
  };
  double rho = a.p[0][i];
  V m{};
  for (int k=1; k<Q; k+=2) {
    const double plus=pull(k), minus=pull(k+1), d=plus-minus;
    rho += plus+minus;
    m = m+V{d*dir[k][0],d*dir[k][1],d*dir[k][2]};
  }
  return m*(1./rho);
}

// Supply the full shear relaxation time, disabling the stress-based
// Smagorinsky solve. Save the viscosity itself, even if tau rounds to tau0.
template<bool recursive, bool hybrid=false>
inline unsigned relax(const Incoming& a, double* out, Index n, int i, int zm, int zp,
                      double tau0, double cw2, const V* gradient, double* beta=nullptr) {
  const double eddy=viscosity(gradient[0],gradient[1],gradient[2],cw2);
  const unsigned bad = collide<recursive,false,false,hybrid>(
      a,out,n,i,zm,zp,tau0+3.*eddy,0.,0.,gradient,beta);
  out[Q*n+i] = eddy;
  return bad || !(eddy>=0. && std::isfinite(eddy));
}

}  // namespace les::wale
