// ASTRA LES. All velocities, moments, lengths and times inside this file are in lattice units.
// The stored unknowns are post-collision populations. Each cell pulls from its neighbours.
#pragma once

#include "../solver/physics/types.h"
#include <cstddef>

namespace les {
using V = Vec3<double>;
using Index = std::ptrdiff_t;
constexpr int Q = 19;
constexpr int fields = Q + 1;  // last plane stores pre-projection SGS kinematic viscosity
constexpr int dir[Q][3] = {
    {0,0,0}, {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1},
    {1,1,0}, {-1,-1,0}, {1,-1,0}, {-1,1,0}, {1,0,1}, {-1,0,-1},
    {1,0,-1}, {-1,0,1}, {0,1,1}, {0,-1,-1}, {0,1,-1}, {0,-1,1}};
inline V operator+(V a, V b) { return {a.x+b.x, a.y+b.y, a.z+b.z}; }
inline V operator-(V a, V b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
inline V operator*(V a, double s) { return {a.x*s, a.y*s, a.z*s}; }
inline double norm2(V a) { return a.x*a.x + a.y*a.y + a.z*a.z; }
inline double speed_limit2() { return 0.2*0.2; }
inline bool valid(double r, V u) {
  return r > 0.5 && r < 1.5 && norm2(u) < speed_limit2();
}

inline double equilibrium(int k, double r, V u) {
  const double w = k == 0 ? 1./3 : k <= 6 ? 1./18 : 1./36;
  const double e = dir[k][0]*u.x + dir[k][1]*u.y + dir[k][2]*u.z;
  return w*r*(1. + e*(3. + 4.5*e) - 1.5*norm2(u));
}

struct Macro { double rho; V u; };
inline Macro macro(const double* f, Index n, Index i) {
  double r = f[i];
  V m{};
  for (int k=1; k<Q; k+=2) {
    const double a = f[k*n+i], b = f[(k+1)*n+i], d = a-b;
    r += a+b;
    m = m + V{d*dir[k][0], d*dir[k][1], d*dir[k][2]};
  }
  return {r, m*(1./r)};
}

// Six mixed third moments exist on D3Q19. Each term for components abb
// (a != b) is rho u_a u_b^2 + u_a P_bb + 2 u_b P_ab, with P the retained
// post-collision stress. Preserve all lower moments by changing only the
// odd part of each opposite pair and balancing the axis populations.
struct Stress {
  double xx, yy, zz, xy, xz, yz;
};
struct Third {
  double xyy, xzz, yxx, yzz, zxx, zyy;
  Third(double r, V u, Stress p={}) {
    const double xx = r*u.x*u.x+p.xx;
    const double yy = r*u.y*u.y+p.yy;
    const double zz = r*u.z*u.z+p.zz;
    xyy = u.x*yy + 2*u.y*p.xy;
    xzz = u.x*zz + 2*u.z*p.xz;
    yxx = u.y*xx + 2*u.x*p.xy;
    yzz = u.y*zz + 2*u.z*p.yz;
    zxx = u.z*xx + 2*u.x*p.xz;
    zyy = u.z*yy + 2*u.y*p.yz;
  }
  void add(double* f, Index n) const {
    auto pair = [&](int k, double d) { f[k*n] += d; f[(k+1)*n] -= d; };
    pair(1,-.5*(xyy+xzz));
    pair(3,-.5*(yxx+yzz));
    pair(5,-.5*(zxx+zyy));
    pair(7,.25*(xyy+yxx));
    pair(9,.25*(xyy-yxx));
    pair(11,.25*(xzz+zxx));
    pair(13,.25*(xzz-zxx));
    pair(15,.25*(yzz+zyy));
    pair(17,.25*(yzz-zyy));
  }
};

// Boundary reconstruction and immersed impulses preserve the source stress.
// Re-evaluate the recursive terms when the local mean velocity changes.
inline Third third_change(const double* f, Index n, Macro before, Macro after) {
  const auto [r,u] = before;
  const auto [s,v] = after;
  auto sum = [&](int k) { return f[k*n]+f[(k+1)*n]; };
  const double xy = sum(7), yx = sum(9), xz = sum(11), zx = sum(13);
  const double yz = sum(15), zy = sum(17);
  const Stress p{
      sum(1)+(xy+yx)+(xz+zx)-r*(1./3+u.x*u.x),
      sum(3)+(xy+yx)+(yz+zy)-r*(1./3+u.y*u.y),
      sum(5)+(xz+zx)+(yz+zy)-r*(1./3+u.z*u.z),
      xy-yx-r*u.x*u.y, xz-zx-r*u.x*u.z, yz-zy-r*u.y*u.z};
  Third a(r,u,p), b(s,v,p);
  b.xyy -= a.xyy; b.xzz -= a.xzz; b.yxx -= a.yxx;
  b.yzz -= a.yzz; b.zxx -= a.zxx; b.zyy -= a.zyy;
  return b;
}

// Second-order regularized D3Q19. Projection retains the shear part of the second
// non-equilibrium moment. Default trace relaxation at rate 1 damps dilatational waves.
// Both equilibria and retained stresses are evaluated together, in opposite pairs.
struct Incoming { const double* p[Q]; };
template<bool recursive, bool coarse=false, bool cavity=false, bool hybrid=false>
inline unsigned collide(const Incoming& a, double* out, Index n, int i, int zm, int zp,
                        double tau0, double cs2, double keep_bulk=0.,
                        const V* gradient=nullptr, double* beta=nullptr) {
  static_assert(!(coarse && cavity));
  static_assert(!hybrid || (recursive && !coarse && !cavity));
  const auto& p = a.p;
  const double x = p[1][i]+p[2][i], y = p[3][i]+p[4][i], z = p[5][zm]+p[6][zp];
  const double xy = p[7][i]+p[8][i], yx = p[9][i]+p[10][i];
  const double xz = p[11][zm]+p[12][zp], zx = p[13][zp]+p[14][zm];
  const double yz = p[15][zm]+p[16][zp], zy = p[17][zp]+p[18][zm];
  const double dxy = p[7][i]-p[8][i], dyx = p[9][i]-p[10][i];
  const double dxz = p[11][zm]-p[12][zp], dzx = p[13][zp]-p[14][zm];
  const double dyz = p[15][zm]-p[16][zp], dzy = p[17][zp]-p[18][zm];
  const double plane_xy = xy+yx, plane_xz = xz+zx, plane_yz = yz+zy;
  const double r = (p[0][i]+x)+(y+z)+(plane_xy+plane_xz)+plane_yz, inv = 1./r;
  const double mx = p[1][i]-p[2][i]+(dxy+dyx)+(dxz+dzx);
  const double my = p[3][i]-p[4][i]+(dxy-dyx)+(dyz+dzy);
  const double mz = p[5][zm]-p[6][zp]+(dxz-dzx)+(dyz-dzy);
  const double u = mx*inv, v = my*inv, w = mz*inv;
  const double x2 = x+plane_xy+plane_xz-mx*u;
  const double y2 = y+plane_xy+plane_yz-my*v;
  const double z2 = z+plane_xz+plane_yz-mz*w;
  const double isotropic = (x2+y2+z2)/3;
  double ax = x2-isotropic, ay = y2-isotropic, az = z2-isotropic;
  double bxy = xy-yx-mx*v, bxz = xz-zx-mx*w, byz = yz-zy-my*w;
  const double s2 = ax*ax + ay*ay + az*az + 2*(bxy*bxy + bxz*bxz + byz*byz);
  // |S| = sqrt(2 Pi':Pi')/(2 rho c_sound^2 tau), tau = tau0 + 3 Cs^2 |S|.
  const double tau = cs2 == 0. ? tau0 :
      0.5*(tau0 + std::sqrt(tau0*tau0 + 18*cs2*inv*std::sqrt(2*s2)));
  out[Q*n+i] = (tau-tau0)/3;
  if constexpr (hybrid) {
    // HRR with a bounded local weight. Compare the incoming deviatoric
    // stress against its Chapman-Enskog estimate from streamed velocities.
    // The original guard below still uses the unblended s2.
    const V gx=gradient[0], gy=gradient[1], gz=gradient[2];
    const double t=(gx.x+gy.y+gz.z)/3., scale=-r*tau/3.;
    const double ex=ax-2.*scale*(gx.x-t), ey=ay-2.*scale*(gy.y-t), ez=az-2.*scale*(gz.z-t);
    const double exy=bxy-scale*(gx.y+gy.x), exz=bxz-scale*(gx.z+gz.x), eyz=byz-scale*(gy.z+gz.y);
    const double e2=ex*ex+ey*ey+ez*ez+2.*(exy*exy+exz*exz+eyz*eyz);
    const double defect=2.25*inv*inv*e2;
    if (!(defect>=0. && std::isfinite(defect))) return 1;
    const double b=defect/(1.+defect);
    if (!(b>=0. && b<=1.)) return 1;
    *beta=b;
    ax-=b*ex; ay-=b*ey; az-=b*ez;
    bxy-=b*exy; bxz-=b*exz; byz-=b*eyz;
    // A very narrow sharp cut can produce an extreme finite gradient.
    // Reject excessive reconstructed stress as well as excessive raw stress.
    if (!(ax*ax+ay*ay+az*az+2.*(bxy*bxy+bxz*bxz+byz*byz)<1.)) return 1;
  }
  const double keep = 1. - 1./tau;
  double base = r - 1.5*(mx*u + my*v + mz*w);
  double sx = 4.5*(mx*u+keep*ax), sy = 4.5*(my*v+keep*ay), sz = 4.5*(mz*w+keep*az);
  // Under acoustic scaling the coarse grid halves tau_b-1/2. A sealed
  // cavity may select its own trace relaxation for acoustic comparisons.
  double bulk = 0.;
  if constexpr (coarse || cavity) {
    if constexpr (coarse) bulk = (r/3.-isotropic)/3.;  // tau_b=3/4
    else bulk = (isotropic-r/3.)*keep_bulk;
    base -= 4.5*bulk;
    sx += 4.5*bulk;
    sy += 4.5*bulk;
    sz += 4.5*bulk;
  }
  const double txy = 9*(mx*v+keep*bxy), txz = 9*(mx*w+keep*bxz), tyz = 9*(my*w+keep*byz);
  double px = 3*mx, py = 3*my, pz = 3*mz;
  double pxy = px+py, pyx = px-py, pxz = px+pz, pzx = px-pz, pyz = py+pz, pzy = py-pz;
  if constexpr (recursive) {
    // Fuse the pair corrections before multiplication by 1/18 or 1/36.
    Stress p{keep*ax,keep*ay,keep*az,keep*bxy,keep*bxz,keep*byz};
    if constexpr (coarse || cavity) { p.xx+=bulk; p.yy+=bulk; p.zz+=bulk; }
    const Third t(r,{u,v,w},p);
    px -= 9*(t.xyy+t.xzz);
    py -= 9*(t.yxx+t.yzz);
    pz -= 9*(t.zxx+t.zyy);
    pxy += 9*(t.xyy+t.yxx);
    pyx += 9*(t.xyy-t.yxx);
    pxz += 9*(t.xzz+t.zxx);
    pzx += 9*(t.xzz-t.zxx);
    pyz += 9*(t.yzz+t.zyy);
    pzy += 9*(t.yzz-t.zyy);
  }
  out[i] = base/3;
  auto pair = [&](int q, double even, double odd, double weight) {
    out[q*n+i] = (even+odd)*weight;
    out[(q+1)*n+i] = (even-odd)*weight;
  };
  pair(1, base+sx, px, 1./18);
  pair(3, base+sy, py, 1./18);
  pair(5, base+sz, pz, 1./18);
  pair(7, base+sx+sy+txy, pxy, 1./36);
  pair(9, base+sx+sy-txy, pyx, 1./36);
  pair(11, base+sx+sz+txz, pxz, 1./36);
  pair(13, base+sx+sz-txz, pzx, 1./36);
  pair(15, base+sy+sz+tyz, pyz, 1./36);
  pair(17, base+sy+sz-tyz, pzy, 1./36);
  return !valid(r, {u,v,w}) || !(s2 < 1.);
}
}  // namespace les
