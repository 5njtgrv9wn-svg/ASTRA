// Optional fixed two-level, two-rate controller. Included after Flow in flow.cpp.
// No shared memory with other controllers. The uniform kernels still own all
// collision, geometry, inlet, outlet and immersed-boundary operations.
#pragma once
#include <array>
#include <atomic>

namespace les {

class Refinement {
  using Dims = std::array<int,3>;
  struct Axis {
    int global, origin, size;
    bool cut;
    Axis(int n, int start, int count, int coarse, bool wraps)
        : global(n), origin(start), size(count), cut(count!=n) {
      if (global<1 || (global!=1 && (global%2==int(wraps))) ||
          global/2+int(!wraps || global==1)!=coarse || start<0 ||
          size>global-start || start%2 ||
          (cut ? (count%2==0 || count<13 || start<4 || global-start-count<4)
               : (!wraps || start!=0)))
        throw std::invalid_argument("invalid 2:1 grid alignment or interface clearance");
    }
    int depth(int x) const noexcept {
      return cut ? std::min(x-origin,origin+size-1-x) : std::numeric_limits<int>::max();
    }
    double weight(int x) const noexcept {
      const int d=depth(x);
      return d<2 ? 0. : d==2 ? .5 : 1.;
    }
  };
  struct Point { int i,j,k,id; };
  struct Moment {
    double r;
    V j;
    Moment operator+(Moment b) const { return {r+b.r,j+b.j}; }
    Moment operator-(Moment b) const { return {r-b.r,j-b.j}; }
    Moment operator*(double a) const { return {r*a,j*a}; }
    V velocity() const { return j*(1./r); }
    V gradient(Moment derivative) const {
      return (derivative.j-velocity()*derivative.r)*(1./r);
    }
  };
  struct Along { Moment s,d; };
  struct Plane { Moment s,dy,dz; };
  struct Jet { Moment s,dx,dy,dz; };

  Flow &f, &c;
  Axis x,y,z;
  std::vector<Point> incoming, outgoing, shared;
  std::vector<int> donors;
  std::vector<Moment> donor;
  std::array<double,9> statistics{};

  size_t transfer_workers(size_t n) const noexcept {
    return std::min(size_t(f.workers),std::max(size_t(1),n/1024));
  }

#include "reflux.h"
#include "trace.h"

  int depth(int i, int j, int k) const noexcept {
    return std::min({x.depth(i),y.depth(j),z.depth(k)});
  }

  // Postcollision density and momentum in common lattice units.
  static Moment at(const double* a, Index n, Index id) noexcept {
    double r=a[id];
    V m{};
    for (int q=1; q<Q; q+=2) {
      const double p=a[q*n+id], b=a[(q+1)*n+id], d=p-b;
      r+=p+b;
      m=m+V{d*dir[q][0],d*dir[q][1],d*dir[q][2]};
    }
    return {r,m};
  }

  // Stream only the valid portions of a partially covered z row. An empty
  // interval must be skipped, including periodic endpoints. Complete rows
  // use Flow::stream_row. The open boundary stays entirely on the coarse grid.
  template<bool rr,bool coarse=false>
  static unsigned partial(Flow& a, int i, int j, int begin, int end) {
    if (begin>=end) return 0;
    Incoming in;
    for (int q=0; q<Q; ++q)
      in.p[q]=a.current.data()+a.n*q+
          a.site(wrap(i-dir[q][0],a.nx),wrap(j-dir[q][1],a.ny),0);
    double* out=a.candidate.data()+a.site(i,j,0);
    unsigned bad=0;
    if (!begin) bad |= collide<rr,coarse>(in,out,a.n,0,a.nz-1,1,a.tau,a.cs2);
    for (int k=std::max(1,begin); k<std::min(end,a.nz-1); ++k)
      bad |= collide<rr,coarse>(in,out,a.n,k,k-1,k+1,a.tau,a.cs2);
    if (end==a.nz) bad |= collide<rr,coarse>(in,out,a.n,a.nz-1,a.nz-2,0,a.tau,a.cs2);
    return bad;
  }

  template<bool rr>
  void outer() {
    const size_t rows=size_t(c.periodic ? c.nx : c.nx-2)*c.ny;
    run_workers(rows,c.workers,[&](size_t lo, size_t hi) {
      for (size_t row=lo; row<hi; ++row) {
        const int i=int(row/c.ny)+int(!c.periodic), j=int(row%c.ny);
        unsigned bad=0;
        if (std::min(x.depth(2*i),y.depth(2*j))<4) {
          bad=c.stream_row<rr,true>(i,j);
        } else if (z.cut) {
          bad=partial<rr,true>(c,i,j,0,z.origin/2+2);
          bad|=partial<rr,true>(c,i,j,(z.origin+z.size-1)/2-1,c.nz);
        }
        c.errors[row]=bad;
        if (!c.periodic && (i==1 || (i==c.nx-2 && !c.outlet.enabled()))) {
          const int edge=i==1 ? 0 : c.nx-1;
          for (int k=0; k<c.nz; ++k) c.end_plane(c.site(edge,j,k),c.site(i,j,k),i==1,k);
        }
      }
    });
    if (std::find(c.errors.begin(),c.errors.begin()+rows,1u)!=c.errors.begin()+rows)
      throw std::runtime_error("coarse predictor outside low-Mach limits");
    if (c.outlet.enabled()) c.outlet.update(c.current.data(),c.candidate.data(),c.n,c.recursive);
    c.predicted=true;
  }

  template<bool rr>
  void inner(int skip) {
    const int start=x.cut?skip:0, left=y.cut?skip:0;
    const int size=f.ny-2*left;
    const size_t rows=size_t(f.nx-2*start)*size;
    run_workers(rows,f.workers,[&](size_t lo, size_t hi) {
      for (size_t row=lo; row<hi; ++row) {
        const int i=int(row/size)+start, j=int(row%size)+left;
        f.errors[row]=z.cut ? partial<rr>(f,i,j,skip,f.nz-skip) : f.stream_row<rr>(i,j);
      }
    });
    if (std::find(f.errors.begin(),f.errors.begin()+rows,1u)!=f.errors.begin()+rows)
      throw std::runtime_error("fine predictor outside low-Mach limits");
  }

  // Complete the postcollision state from target-lattice spatial derivatives.
  // Pi_post = -2 rho csound^2 (tau_eff - 1) dev(S). No division by tau-1.
  // Deviatoric relaxation and recursive terms exactly match lattice.h.
  template<bool coarse=false>
  static bool encode(Flow& a, int id, double r, V u, V dx, V dy, V dz) noexcept {
    const double trace=(dx.x+dy.y+dz.z)/3.;
    const double xx=dx.x-trace, yy=dy.y-trace, zz=dz.z-trace;
    const double xy=.5*(dx.y+dy.x), xz=.5*(dx.z+dz.x), yz=.5*(dy.z+dz.y);
    const double ss=xx*xx+yy*yy+zz*zz+2*(xy*xy+xz*xz+yz*yz);
    const double sgs=a.cs2==0. ? 0. : a.cs2*std::sqrt(2.*ss);
    const double q=(2./3)*r*(1.-a.tau-3.*sgs);
    if (!(valid(r,u) && ss*q*q<1. && std::isfinite(sgs))) return false;
    const double bulk=coarse ? r*trace/6. : 0.;
    const Stress p{q*xx+bulk,q*yy+bulk,q*zz+bulk,q*xy,q*xz,q*yz};
    const Index n=a.n;
    double* out=a.candidate.data()+id;
    const double base=r*(1.-1.5*norm2(u))-4.5*bulk;
    const double ax=4.5*(r*u.x*u.x+p.xx), ay=4.5*(r*u.y*u.y+p.yy), az=4.5*(r*u.z*u.z+p.zz);
    const double axy=9*(r*u.x*u.y+p.xy), axz=9*(r*u.x*u.z+p.xz), ayz=9*(r*u.y*u.z+p.yz);
    const double mx=3*r*u.x, my=3*r*u.y, mz=3*r*u.z;
    auto pair=[&](int k, double even, double odd, double w) {
      out[k*n]=(even+odd)*w;
      out[(k+1)*n]=(even-odd)*w;
    };
    out[0]=base/3.;
    pair(1,base+ax,mx,1./18);
    pair(3,base+ay,my,1./18);
    pair(5,base+az,mz,1./18);
    pair(7,base+ax+ay+axy,mx+my,1./36);
    pair(9,base+ax+ay-axy,mx-my,1./36);
    pair(11,base+ax+az+axz,mx+mz,1./36);
    pair(13,base+ax+az-axz,mx-mz,1./36);
    pair(15,base+ay+az+ayz,my+mz,1./36);
    pair(17,base+ay+az-ayz,my-mz,1./36);
    if (a.recursive) Third(r,u,p).add(out,n);
    out[Q*n]=sgs;
    return true;
  }

  // Coarse receiver, four fine intervals inside each refined face. The
  // conserved variables are coincident. A binomial filter in both transverse
  // directions suppresses aliasing of the centered strain estimate. The factor
  // 2 converting fine to coarse gradients cancels the centered 1/2.
  bool restrict_one(Point p) {
    const Moment m=at(f.candidate.data(),f.n,f.site(p.i,p.j,p.k));
    V dx{},dy{},dz{};
    const int span=f.ny==1 ? 0 : 1;
    for (int a=-1; a<=1; ++a) {
      const int i=wrap(p.i+a,f.nx);
      const double wx=a==0 ? .5 : .25;
      for (int b=-span; b<=span; ++b) {
        const int j=wrap(p.j+b,f.ny);
        const double wy=span==0 ? 1. : b==0 ? .5 : .25;
        for (int d=-1; d<=1; ++d) {
          const int k=wrap(p.k+d,f.nz);
          const double wz=d==0 ? .5 : .25;
          const V v=at(f.candidate.data(),f.n,f.site(i,j,k)).velocity();
          dx=dx+v*(a*wy*wz);
          dy=dy+v*(b*wx*wz);
          dz=dz+v*(d*wx*wy);
        }
      }
    }
    return encode<true>(c,p.id,m.r,m.velocity(),dx,dy,dz);
  }

  // Interpolate density and momentum with the centered cubic midpoint rule.
  // Differentiate the tensor product in each coordinate. At coincident nodes
  // use centered differences. All derivatives here are per *fine* spacing.
  static Moment mean(Moment a, Moment b, Moment d, Moment e) {
    return ((b+d)*9.-(a+e))*(1./16);
  }
  static Moment slope(Moment a, Moment b, Moment d, Moment e) {
    return ((d-b)*27.+(a-e))*(1./48);
  }
  template<bool hz>
  Along line(int i, int j, int k) const {
    const Moment* d=donor.data()+c.site(i,j,0);
    const auto a=d[wrap(k-1,c.nz)], b=d[k], u=d[wrap(k+1,c.nz)];
    if constexpr (!hz) return {b,(u-a)*.25};
    const auto e=d[wrap(k+2,c.nz)];
    return {mean(a,b,u,e),slope(a,b,u,e)};
  }
  template<bool hy, bool hz>
  Plane plane(int i, int j, int k) const {
    const auto b=line<hz>(i,j,k);
    if (c.ny==1) return {b.s,{},b.d};
    const auto a=line<hz>(i,wrap(j-1,c.ny),k), d=line<hz>(i,wrap(j+1,c.ny),k);
    if constexpr (!hy) return {b.s,(d.s-a.s)*.25,b.d};
    const auto e=line<hz>(i,wrap(j+2,c.ny),k);
    return {mean(a.s,b.s,d.s,e.s),slope(a.s,b.s,d.s,e.s),mean(a.d,b.d,d.d,e.d)};
  }
  template<bool hx, bool hy, bool hz>
  Jet jet(int i, int j, int k) const {
    const auto a=plane<hy,hz>(wrap(i-1,c.nx),j,k), b=plane<hy,hz>(i,j,k);
    const auto d=plane<hy,hz>(wrap(i+1,c.nx),j,k);
    if constexpr (!hx) return {b.s,(d.s-a.s)*.25,b.dy,b.dz};
    const auto e=plane<hy,hz>(wrap(i+2,c.nx),j,k);
    return {mean(a.s,b.s,d.s,e.s),slope(a.s,b.s,d.s,e.s),
            mean(a.dy,b.dy,d.dy,e.dy),mean(a.dz,b.dz,d.dz,e.dz)};
  }
  template<bool hx, bool hy>
  Jet along_z(int i, int j, int k) const {
    return k%2 ? jet<hx,hy,true>(i/2,j/2,k/2) : jet<hx,hy,false>(i/2,j/2,k/2);
  }
  template<bool hx>
  Jet along_y(int i, int j, int k) const {
    return j%2 ? along_z<hx,true>(i,j,k) : along_z<hx,false>(i,j,k);
  }
  bool prolong_one(Point p) {
    const Jet a=p.i%2 ? along_y<true>(p.i,p.j,p.k) : along_y<false>(p.i,p.j,p.k);
    return encode(f,p.id,a.s.r,a.s.velocity(),a.s.gradient(a.dx),
                  a.s.gradient(a.dy),a.s.gradient(a.dz));
  }

  void transfer(bool midpoint=false) {
    // Only the immediate ghosts at depth 1 stream into the active domain.
    // Apply the same spatial interpolation after *each* fine prediction.
    // At the midpoint use bracketing exterior moments and the accepted
    // virtual common correction. Depth 4 already has a fine midpoint.
    std::atomic<bool> failed{false};
    if (!midpoint) run_workers(outgoing.size(),transfer_workers(outgoing.size()),[&](size_t lo, size_t hi) {
      for (size_t k=lo; k<hi; ++k) if (!restrict_one(outgoing[k])) failed=true;
    });
    if (failed) throw std::runtime_error("fine to coarse transfer outside low-Mach limits");
    run_workers(donors.size(),transfer_workers(donors.size()),[&](size_t lo, size_t hi) {
      for (size_t k=lo; k<hi; ++k) {
        const int id=donors[k];
        if (midpoint) {
          const int i=id/c.nz/c.ny, j=id/c.nz%c.ny, h=id%c.nz;
          double sgs;
          donor[id]=depth(2*i,2*j,2*h)==4 ?
              at(f.candidate.data(),f.n,f.site(2*i-x.origin,2*j-y.origin,2*h-z.origin)) :
              exterior(i,j,h,true,sgs);
        } else {
          donor[id]=at(c.candidate.data(),c.n,id);
        }
      }
    });
    run_workers(incoming.size(),transfer_workers(incoming.size()),[&](size_t lo, size_t hi) {
      for (size_t k=lo; k<hi; ++k) if (!prolong_one(incoming[k])) failed=true;
    });
    if (failed) throw std::runtime_error("coarse to fine transfer outside low-Mach limits");
  }

  // Only the exterior and shared layer are read on the coarse grid. Keep
  // the original shared predictor visible throughout an odd-time trial.
  Moment exterior(int i, int j, int k, bool odd, double& sgs) const noexcept {
    const Index id=c.site(i,j,k);
    const auto a=at(c.current.data(),c.n,id);
    sgs=2.*c.current[Q*c.n+id];  // express turbulent viscosity in fine units
    if (!odd) return a;
    sgs=.5*sgs+c.candidate[Q*c.n+id];
    const auto b=projected && c.slot[id]>=0 ? at(common[c.slot[id]].original.data(),1,0)
                                           : at(c.candidate.data(),c.n,id);
    const auto mid=(a+b)*.5;
    if (c.slot[id]<0) return mid;
    const auto& m=common[c.slot[id]];
    return mid-m.half*(m.fraction/(1.-m.fraction));
  }
  void sample(int i, int j, int k, bool odd, double* u, double* r, double* sgs) const noexcept {
    if (depth(i,j,k)>=2) {
      f.read_site(f.site(i-x.origin,j-y.origin,k-z.origin),u,r,sgs);
      return;
    }
    Moment m{};
    double nu=0.;
    for (int a=0; a<=i%2; ++a)
      for (int b=0; b<=j%2; ++b)
        for (int d=0; d<=k%2; ++d) {
          double v;
          m=m+exterior(wrap(i/2+a,c.nx),wrap(j/2+b,c.ny),wrap(k/2+d,c.nz),odd,v);
          nu+=v;
        }
    const double scale=1./double(1<<((i%2)+(j%2)+(k%2)));
    write3(u,m.velocity());
    *r=m.r*scale;
    *sgs=nu*scale;
  }

 public:
  Refinement(Flow& fine, Flow& coarse, Dims n, Dims lo) : f(fine), c(coarse),
      x(n[0],lo[0],f.nx,c.nx,c.periodic), y(n[1],lo[1],f.ny,c.ny,true),
      z(n[2],lo[2],f.nz,c.nz,true), donor(c.n) {
    if (f.cw2>0. || c.cw2>0.) throw std::invalid_argument("WALE requires a uniform grid");
    if (!f.periodic || c.channel || f.recursive!=c.recursive || (!x.cut && !y.cut && !z.cut))
      throw std::invalid_argument("unsupported boundary or collision in refinement");
    for (int i=0; i<f.nx; ++i) for (int j=0; j<f.ny; ++j) for (int k=0; k<f.nz; ++k) {
      const int a=i+x.origin,b=j+y.origin,d=k+z.origin;
      if (depth(a,b,d)==1) incoming.push_back({a,b,d,int(f.site(i,j,k))});
    }
    for (int i=0; i<c.nx; ++i) for (int j=0; j<c.ny; ++j) for (int k=0; k<c.nz; ++k) {
      const int a=2*i,b=2*j,d=2*k,id=int(c.site(i,j,k));
      const int layer=depth(a,b,d);
      if (layer>=-2 && layer<=4) donors.push_back(id);
      if (layer==2 || layer==4) (layer==2?shared:outgoing).push_back(
          {a-x.origin,b-y.origin,d-z.origin,id});
    }
    if (incoming.empty() || outgoing.empty() || shared.empty())
      throw std::invalid_argument("refinement lacks complete transfer surfaces");
    const Axis* axes[3]={&x,&y,&z};
    setup_trace();
    for (int d=0; d<3; ++d) if (axes[d]->cut) {
      faces.emplace_back(d,1,axes);
      faces.emplace_back(d,-1,axes);
    }
    reset();
  }

  void reset() noexcept {
    // Preserve valid dormant cells in both buffers even with truncated sweeps.
    std::copy(f.current.begin(),f.current.end(),f.candidate.begin());
    std::copy(c.current.begin(),c.current.end(),c.candidate.begin());
    f.rollback();
    c.rollback();
    projected=false;
  }
  void initialize(const double* u, const double* rho, double speed, double density) {
    // Validate both levels before changing either current buffer.
    auto stage=[&](Flow& a, int i, int j, int k, Index site) {
      const Index id=(Index(i)*y.global+j)*z.global+k;
      const double r=rho ? rho[id]/density : 1.;
      const V v{u[3*id]/speed,u[3*id+1]/speed,u[3*id+2]/speed};
      if (!valid(r,v)) throw std::runtime_error("initial field outside low-Mach limits");
      for (int q=0; q<Q; ++q) a.candidate[q*a.n+site]=equilibrium(q,r,v);
      a.candidate[Q*a.n+site]=0.;
      if (a.recursive) Third(r,v).add(a.candidate.data()+site,a.n);
    };
    try {
      for (int i=0; i<c.nx; ++i) for (int j=0; j<c.ny; ++j) for (int k=0; k<c.nz; ++k)
        stage(c,2*i,2*j,2*k,c.site(i,j,k));
      for (int i=0; i<f.nx; ++i) for (int j=0; j<f.ny; ++j) for (int k=0; k<f.nz; ++k)
        stage(f,i+x.origin,j+y.origin,k+z.origin,f.site(i,j,k));
    } catch (...) {
      reset();
      throw;
    }
    commit(true);
    reset();
  }
  void commit(bool second) noexcept {
    f.commit();
    if (second) c.commit();
    projected=false;
  }
  void coarse_prediction(double ramp, double gust) {
    if (c.predicted) return;
    c.stream=c.freestream*ramp;
    c.stream.z+=gust;
    if (c.recursive) outer<true>();
    else outer<false>();
  }
  void fine_prediction(bool second, double* stats, size_t length) {
    if (length!=statistics.size()) throw std::invalid_argument("invalid exchange statistics size");
    if (!c.predicted) throw std::runtime_error("a coarse forward estimate is required");
    if (!f.predicted) {
      f.reset_support(false);
      if (f.surface) f.surface->reset(f.candidate.data(),f.slot.data(),false);
      if (f.recursive) inner<true>(2);
      else inner<false>(2);
      reconcile(second);
      if (second) {
        match_trace();
        transfer();
      } else {
        midpoint_trace();
        transfer(true);
      }
      f.predicted=true;
    }
    if (second) std::copy(statistics.begin(),statistics.end(),stats);
  }

  bool read(bool odd, size_t count, const std::int64_t* sites,
            double* u, double* r, double* sgs) const noexcept {
    if (odd && !c.predicted) return false;
    if (!sites && count!=size_t(x.global)*y.global*z.global) return false;
    for (size_t t=0; t<count; ++t) {
      const auto i=sites ? sites[3*t]   : std::int64_t(t/z.global/y.global);
      const auto j=sites ? sites[3*t+1] : std::int64_t(t/z.global%y.global);
      const auto k=sites ? sites[3*t+2] : std::int64_t(t%z.global);
      if (i<0 || i>=x.global || j<0 || j>=y.global || k<0 || k>=z.global) return false;
      sample(int(i),int(j),int(k),odd,u+3*t,r+t,sgs+t);
    }
    return true;
  }

  // Include the two independent traces at the common nodes. A trilinear
  // interpolation of positive densities and momenta cannot exceed these
  // speed bounds, because the resulting velocity is a convex combination.
  void extrema(bool odd, double* values) const {
    if (odd && !c.predicted) throw std::runtime_error("coarse midpoint unavailable");
    std::fill_n(values,3,0.);
    auto check=[&](Moment a, double sgs) {
      values[0]=std::max(values[0],norm2(a.velocity()));
      values[1]=std::max(values[1],std::abs(a.r-1.));
      values[2]=std::max(values[2],sgs);
    };
    for (int i=0; i<c.nx; ++i) for (int j=0; j<c.ny; ++j) for (int k=0; k<c.nz; ++k) {
      if (depth(2*i,2*j,2*k)>2) continue;
      double sgs;
      const auto a=exterior(i,j,k,odd,sgs);
      check(a,sgs);
    }
    for (int i=0; i<f.nx; ++i) for (int j=0; j<f.ny; ++j) for (int k=0; k<f.nz; ++k) {
      if (depth(i+x.origin,j+y.origin,k+z.origin)<2) continue;
      const Index id=f.site(i,j,k);
      check(at(f.current.data(),f.n,id),f.current[Q*f.n+id]);
    }
    values[0]=std::sqrt(values[0]);
  }

  // Trapezoidal partition on the common even planes. Exact on constant
  // fields and linear segments. Report the actual drift, never subtract it.
  void integrals(bool odd, double* sums) const {
    if (odd && !c.predicted) throw std::runtime_error("coarse midpoint unavailable");
    std::fill_n(sums,6,0.);
    auto add=[&](Moment a,double w) {
      sums[0]+=w;
      sums[1]+=w*(a.r-1.);
      sums[2]+=w*a.j.x;
      sums[3]+=w*a.j.y;
      sums[4]+=w*a.j.z;
      sums[5]+=.5*w*norm2(a.j)/a.r;
    };
    for (int i=0; i<c.nx; ++i) for (int j=0; j<c.ny; ++j) for (int k=0; k<c.nz; ++k) {
      const double outside=1.-x.weight(2*i)*y.weight(2*j)*z.weight(2*k);
      const double end=!c.periodic && (i==0 || i==c.nx-1) ? .5 : 1.;
      double sgs;
      if (outside) add(exterior(i,j,k,odd,sgs),outside*end*(y.global==1 ? 4. : 8.));
    }
    for (int i=0; i<f.nx; ++i) for (int j=0; j<f.ny; ++j) for (int k=0; k<f.nz; ++k) {
      const double inside=x.weight(i+x.origin)*y.weight(j+y.origin)*z.weight(k+z.origin);
      if (inside) add(at(f.current.data(),f.n,f.site(i,j,k)),inside);
    }
  }
};
}  // namespace les
