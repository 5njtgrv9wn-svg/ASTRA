// Private part of Refinement. At two fine intervals from a cut face the
// coarse and fine grids both evolve independently. Match their conserved
// moments without throwing away the fine variation between coarse nodes.

  struct Common {
    std::array<double,Q> original;
    Moment delta, half;
    double fraction=0.;
  };
  struct Interpolate {
    int site, count, index[4];
  };
  std::vector<Common> common;
  std::vector<Interpolate> trace;
  bool projected=false;

  void setup_trace() {
    // The coarse child never has markers or a body. Reuse its sparse
    // lookup array for the common coarse layer, with -1 elsewhere.
    common.resize(shared.size());
    for (size_t i=0; i<shared.size(); ++i) c.slot[shared[i].id]=int(i);
    for (int a=0; a<f.nx; ++a) for (int b=0; b<f.ny; ++b) for (int d=0; d<f.nz; ++d) {
      const int i=a+x.origin, j=b+y.origin, k=d+z.origin;
      if (depth(i,j,k)!=2) continue;
      Interpolate h{int(f.site(a,b,d)),0,{}};
      // At least one global index is even on this surface. Thus P is
      // bilinear at most, also at edges, corners and periodic wraparound.
      for (int m=0; m<=i%2; ++m)
        for (int n=0; n<=j%2; ++n)
          for (int l=0; l<=k%2; ++l) {
            const auto site=c.site(wrap(i/2+m,c.nx),wrap(j/2+n,c.ny),wrap(k/2+l,c.nz));
            if (c.slot[site]<0 || h.count>=4)
              throw std::runtime_error("incomplete common trace");
            h.index[h.count++]=c.slot[site];
          }
      const double mass=x.weight(i)*y.weight(j)*z.weight(k)/h.count;
      for (int r=0; r<h.count; ++r) common[h.index[r]].fraction+=mass;
      trace.push_back(h);
    }
    for (size_t i=0; i<shared.size(); ++i) {
      const auto p=shared[i];
      const double inside=x.weight(p.i+x.origin)*y.weight(p.j+y.origin)*z.weight(p.k+z.origin);
      const double coarse=(y.global==1 ? 4. : 8.)*(1.-inside);
      double& fine=common[i].fraction;
      fine/=fine+coarse;
    }
  }

  void midpoint_trace() {
    // At the midpoint use the unmodified bracketing coarse moments.
    // Save the fine update P. Its opposite impulse at the common coarse
    // layer is virtual until the actual coarse step is ready to commit.
    for (size_t i=0; i<shared.size(); ++i) {
      const auto p=shared[i];
      auto& m=common[i];
      const auto a=at(f.candidate.data(),f.n,f.site(p.i,p.j,p.k));
      const auto b=(at(c.current.data(),c.n,p.id)+at(c.candidate.data(),c.n,p.id))*.5;
      m.half=(b-a)*(1.-m.fraction);
      m.delta=m.half;
    }
    fine_trace();
  }

  void match_trace() {
    // Snapshot before mutating a value visible through a committed odd-time
    // diagnostic. On a retry after failure restore the precise raw predictor.
    double sr=0.,mr=0.,su=0.,mu=0.;
    for (size_t i=0; i<shared.size(); ++i) {
      const auto p=shared[i];
      auto& m=common[i];
      if (projected) {
        for (int q=0; q<Q; ++q) c.candidate[q*c.n+p.id]=m.original[q];
      } else {
        for (int q=0; q<Q; ++q) m.original[q]=c.candidate[q*c.n+p.id];
      }
      const auto a=at(f.candidate.data(),f.n,f.site(p.i,p.j,p.k));
      const auto b=at(m.original.data(),1,0);
      m.delta=b-a;
      const double dr=std::abs(m.delta.r), du=norm2(a.velocity()-b.velocity());
      sr+=dr*dr;
      su+=du;
      mr=std::max(mr,dr);
      mu=std::max(mu,du);
    }
    const double count=double(shared.size());
    const auto delta=first_flux+flux_correction();
    statistics={count,std::sqrt(sr/count),mr,std::sqrt(su/count),std::sqrt(mu),
                delta.r,delta.j.x,delta.j.y,delta.j.z};

    // With raw common mismatch D and the earlier fine update P, the coarse
    // update is -a(D+P) and the second fine update is (1-a)D-aP. Thus
    // the traces coincide and the sum over both subintervals conserves
    // weighted density and momentum even at corners.
    projected=true;
    std::atomic<bool> failed{false};
    run_workers(common.size(),transfer_workers(common.size()),[&](size_t lo,size_t hi) {
      for (size_t i=lo; i<hi; ++i) {
        auto& m=common[i];
        const auto correction=(m.delta+m.half)*(-m.fraction);
        if (!shift(c,shared[i].id,correction)) failed=true;
        m.delta=m.delta+correction;
      }
    });
    if (failed) throw std::runtime_error("common coarse trace outside low-Mach limits");
    fine_trace();
  }
  void fine_trace() {
    std::atomic<bool> failed{false};
    run_workers(trace.size(),transfer_workers(trace.size()),[&](size_t lo,size_t hi) {
      for (size_t i=lo; i<hi; ++i) {
        const Interpolate& p=trace[i];
        Moment s{};
        for (int r=0; r<p.count; ++r) s=s+common[p.index[r]].delta;
        if (!shift(f,p.site,s*(1./p.count))) failed=true;
      }
    });
    if (failed) throw std::runtime_error("common trace outside low-Mach limits");
  }
