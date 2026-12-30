// Private part of Refinement. Reconcile integrated mass and momentum flux
// on a nodal grid using the exact trapezoidal control-volume partition.
// D3Q19 links have at most two nonzero components, so the product
// difference identity used below holds even at box edges and corners.

  struct Face {
    int normal,sign;      // sign points into the fine region
    int first,last;       // keep the contiguous z axis innermost if possible
    Dims start;
    int nu,nv,cu,cv;
    bool ring_u,ring_v;
    std::vector<Moment> flux,carry,defect;
    Face(int d, int orientation, const Axis* const axes[3]) : normal(d),sign(orientation) {
      first=d==0 ? 1 : 0;
      last=d==2 ? 1 : 2;
      const Axis &n=*axes[d], &u=*axes[first], &v=*axes[last];
      start[d]=sign>0 ? 2 : n.size-3;
      start[first]=u.cut?2:0;
      start[last]=v.cut?2:0;
      ring_u=!u.cut;
      ring_v=!v.cut;
      nu=u.size-4*int(u.cut);
      nv=v.size-4*int(v.cut);
      cu=(nu+1)/2;
      cv=(nv+1)/2;
      flux.resize(size_t(nu)*nv);
      carry.resize(size_t(cu)*cv);
      defect.resize(size_t(cu)*cv);
    }

    Dims point(int i, int j) const {
      Dims q=start;
      q[first]+=i;
      q[last]+=j;
      return q;
    }

    static double w(int i, int n, int offset, bool ring) {
      if (n==1) return offset==0 ? 1. : 0.;
      if (!ring && ((i==0 && offset<0) || (i==n-1 && offset>0))) return 0.;
      if (!ring && (i==0 || i==n-1)) return .5;
      return offset==0 ?.5 : .25;
    }

    // The transpose of linear interpolation with face trapezoid weights.
    // This quadrature conserves the integrated fine flux, endpoints included.
    Moment restrict_flux(int i, int j) const {
      Moment a{};
      for (int du=-1; du<=1; ++du) {
        const double wu=w(2*i,nu,du,ring_u);
        if (!wu) continue;
        const int u=wrap(2*i+du,nu);
        for (int dv=-1; dv<=1; ++dv) {
          const double wv=w(2*j,nv,dv,ring_v);
          if (wv) a=a+flux[u*nv+wrap(2*j+dv,nv)]*(wu*wv);
        }
      }
      return a;
    }
    // Compare both fluxes in the same trace space. R P is the stencil
    // obtained by linear prolongation P and the weighted transpose R above.
    // Applying R to the fine flux alone would turn a *linear* tangential
    // variation into a false endpoint source at every three-dimensional edge.
    static double rp_weight(int i, int n, int offset, bool ring) {
      if (n==1) return offset==0 ? 1. : 0.;
      if (offset==0) return .75;
      if (!ring && (i==0 || i==n-1)) return i+offset>=0 && i+offset<n ? .25 : 0.;
      return .125;
    }
    Moment restrict_outer(int i, int j) const {
      Moment a{};
      for (int du=-1; du<=1; ++du) {
        const double wu=rp_weight(i,cu,du,ring_u);
        if (!wu) continue;
        const int u=wrap(i+du,cu);
        for (int dv=-1; dv<=1; ++dv) {
          const double wv=rp_weight(j,cv,dv,ring_v);
          if (wv) a=a+defect[u*cv+wrap(j+dv,cv)]*(wu*wv);
        }
      }
      return a;
    }
    Moment spread(int i, int j) const {
      Moment a{};
      for (int du=0; du<=i%2; ++du)
        for (int dv=0; dv<=j%2; ++dv)
          a=a+defect[wrap(i/2+du,cu)*cv+wrap(j/2+dv,cv)];
      return a*(1./double(1<<((i%2)+(j%2))));
    }
    // Positive binomial smoothing of the *correction only*. Mirrored
    // endpoints retain the trapezoidal integral on a finite face.
    Moment filtered(int i, int j) const {
      Moment a{};
      for (int du=-1; du<=1; ++du) {
        const double wu=w(i,cu,du,ring_u);
        if (!wu) continue;
        const int u=wrap(i+du,cu);
        for (int dv=-1; dv<=1; ++dv) {
          const double wv=w(j,cv,dv,ring_v);
          if (wv) a=a+defect[u*cv+wrap(j+dv,cv)]*(wu*wv);
        }
      }
      return a;
    }
  };
  std::vector<Face> faces;
  Moment first_flux{};

  static Moment face_flux(const Flow& a, const Dims& p, int normal) {
    const int id=int(a.site(p[0],p[1],p[2]));
    const int stride[3]={a.ny*a.nz,a.nz,1};
    const int size[3]={a.nx,a.ny,a.nz};
    Moment flux{};
    for (int q=1; q<Q; q+=2) {
      const int d=dir[q][normal];
      if (!d) continue;
      // Normal flux is the average of the two links straddling
      // the shared nodal plane. For diagonal links split the transverse
      // weight equally between their two tangential endpoints.
      const int dn=d*stride[normal];
      const double *plus=a.current.data()+q*a.n+id, *minus=plus+a.n;
      double up=.5*(plus[0]+plus[-dn]);
      double um=.5*(minus[0]+minus[dn]);
      if (q>6) {
        const int t=dir[q][(normal+1)%3] ? (normal+1)%3 : (normal+2)%3;
        const int h=dir[q][t];
        const int s=(wrap(p[t]-h,size[t])-p[t])*stride[t];
        const int r=(wrap(p[t]+h,size[t])-p[t])*stride[t];
        up=.5*up+.25*(plus[s]+plus[s-dn]);
        um=.5*um+.25*(minus[r]+minus[r+dn]);
      }
      // Subtract the identical constant atmospheric flux on both grids.
      const double density=d*(up-um), m=d*(up+um-(q<=6?1./9:1./18));
      flux.r+=density;
      flux.j=flux.j+V{dir[q][0]*m,dir[q][1]*m,dir[q][2]*m};
    }
    return flux;
  }

  static bool shift(Flow& a, int id, Moment delta) {
    double* g=a.candidate.data()+id;
    const Moment old=at(g,a.n,0), now=old+delta;
    const Macro before{old.r,old.velocity()}, after{now.r,now.velocity()};
    if (!valid(after.rho,after.u)) return false;
    if (a.recursive)
      third_change(g,a.n,before,after).add(g,a.n);
    // Factor the exact equilibrium difference into opposite pairs.
    // Retain the previous non-equilibrium stress on the receiving site.
    const V v=after.u,u=before.u;
    const V h=now.j,b=old.j;
    const double xx=h.x*v.x-b.x*u.x, yy=h.y*v.y-b.y*u.y, zz=h.z*v.z-b.z*u.z;
    const double xy=9.*(h.x*v.y-b.x*u.y), xz=9.*(h.x*v.z-b.x*u.z);
    const double yz=9.*(h.y*v.z-b.y*u.z);
    const double base=delta.r-1.5*(xx+yy+zz);
    const double sx=4.5*xx, sy=4.5*yy, sz=4.5*zz;
    const V m=delta.j*3.;
    const auto pair=[&](int k,double even,double odd,double w) {
      g[k*a.n]+=(even+odd)*w;
      g[(k+1)*a.n]+=(even-odd)*w;
    };
    g[0]+=base/3.;
    pair(1,base+sx,m.x,1./18);
    pair(3,base+sy,m.y,1./18);
    pair(5,base+sz,m.z,1./18);
    pair(7,base+sx+sy+xy,m.x+m.y,1./36);
    pair(9,base+sx+sy-xy,m.x-m.y,1./36);
    pair(11,base+sx+sz+xz,m.x+m.z,1./36);
    pair(13,base+sx+sz-xz,m.x-m.z,1./36);
    pair(15,base+sy+sz+yz,m.y+m.z,1./36);
    pair(17,base+sy+sz-yz,m.y-m.z,1./36);
    return true;
  }

  void reconcile(bool second) {
    std::atomic<bool> failed{false};
    const int stride[3]={f.ny*f.nz,f.nz,1};
    for (Face& face : faces) {
      const auto nf=transfer_workers(face.flux.size()),nc=transfer_workers(face.defect.size());
      run_workers(face.flux.size(),nf,[&](size_t lo,size_t hi) {
        for (size_t q=lo; q<hi; ++q) {
          const auto p=face.point(int(q/face.nv),int(q%face.nv));
          face.flux[q]=face_flux(f,p,face.normal);
        }
      });
      if (!second) run_workers(face.defect.size(),nc,[&](size_t lo,size_t hi) {
        for (size_t q=lo; q<hi; ++q) {
          const auto p=face.point(2*int(q/face.cv),2*int(q%face.cv));
          const Dims b{(p[0]+x.origin)/2,(p[1]+y.origin)/2,(p[2]+z.origin)/2};
          face.defect[q]=face_flux(c,b,face.normal);
        }
      });
      if (!second) run_workers(face.defect.size(),nc,[&](size_t lo,size_t hi) {
        for (size_t q=lo; q<hi; ++q)
          face.carry[q]=face.restrict_outer(int(q/face.cv),int(q%face.cv))*(.5*face.sign);
      });
      // Use half of the coarse flux on each physical subinterval. The fine
      // contribution is measured from the actual state at that subinterval.
      run_workers(face.defect.size(),nc,[&](size_t lo,size_t hi) {
        for (size_t q=lo; q<hi; ++q) {
          const int i=int(q/face.cv), j=int(q%face.cv);
          const Moment fine=face.restrict_flux(i,j)*(.5*face.sign);
          face.defect[q]=face.carry[q]-fine;
        }
      });
      // Reuse the fine face scratch now that all fluxes have been reduced.
      run_workers(face.defect.size(),nc,[&](size_t lo,size_t hi) {
        for (size_t q=lo; q<hi; ++q)
          face.flux[q]=face.filtered(int(q/face.cv),int(q%face.cv));
      });
      std::copy_n(face.flux.begin(),face.defect.size(),face.defect.begin());
      // Spread over a four-layer strip smoothed with [1,2,1]/4 in the
      // normal direction. Double the first weight to account for the
      // half-volume common plane. The trapezoidal integral is exactly 2.
      run_workers(face.flux.size(),nf,[&](size_t lo,size_t hi) {
        for (size_t q=lo; q<hi; ++q) {
          const int i=int(q/face.nv), j=int(q%face.nv);
          const Dims p=face.point(i,j);
          const int id=int(f.site(p[0],p[1],p[2])), dn=face.sign*stride[face.normal];
          const Moment a=face.spread(i,j);
          constexpr double weights[]={.25,.375,.5,.5,.375,.125};
          for (int k=0; k<6; ++k)
            if (!shift(f,id+k*dn,a*weights[k])) failed=true;
        }
      });
    }
    if (failed) throw std::runtime_error("composite flux correction outside low-Mach limits");
    if (!second) first_flux=flux_correction();
  }

  Moment flux_correction() const noexcept {
    Moment total{};
    for (const auto& face : faces) {
      for (int i=0; i<face.cu; ++i) for (int j=0; j<face.cv; ++j) {
        const double wu=!face.ring_u && (i==0 || i+1==face.cu) ? .5 : 1.;
        const double wv=!face.ring_v && (j==0 || j+1==face.cv) ? .5 : 1.;
        total=total+face.defect[i*face.cv+j]*(wu*wv);
      }
    }
    return total*(y.global==1 ? 4. : 8.);
  }

 public:
  size_t history_size() const noexcept {
    size_t n=4*(1+common.size());
    for (const auto& face : faces) n+=4*face.carry.size();
    return n;
  }
  void history(double* a,size_t size,bool restore) {
    if (size!=history_size()) throw std::invalid_argument("invalid flux-register shape");
    auto exchange=[&](Moment& m,bool sum=false) {
      if (restore) {
        if (!(std::isfinite(a[0]) && std::isfinite(norm2(read3(a+1))) &&
              (sum || (std::abs(a[0])<2 && norm2(read3(a+1))<4))))
          throw std::invalid_argument("invalid flux-register entry");
        m={a[0],read3(a+1)};
      } else {
        a[0]=m.r;
        write3(a+1,m.j);
      }
      a+=4;
    };
    for (auto& face : faces) for (auto& m : face.carry) exchange(m);
    for (auto& m : common) exchange(m.half);
    exchange(first_flux,true);
  }
 private:
