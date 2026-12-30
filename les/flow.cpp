// Physical-time LES. Python owns SI conversion and state transitions. No callbacks
// into Python occur while a candidate is being prepared.
#include "lattice.h"
#include "wale.h"
#include "radiation.h"
#include "surface.h"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>
#ifdef __APPLE__
#include "../solver/core/parallel.h"
#else
#include <thread>
#endif

namespace les {

static_assert(sizeof(Index) >= 8 && sizeof(int) == 4, "ASTRA LES requires a 64-bit host ABI");
enum Boundary : int { Open = 0, Periodic = 1, Channel = 2, Radiation = 3 };

Index grid_size(int x, int y, int z) {
  // Every flattened node ID and sparse support slot is a signed 32-bit int.
  // Plane offsets and sizes use Index, including the 20 contiguous fields.
  if (x < 4 || y < 1 || z < 4 || x > std::numeric_limits<int>::max()/y/z)
    throw std::invalid_argument("invalid lattice dimensions");
  return Index(x)*y*z;
}

template<class F>
void run_workers(size_t rows, size_t workers, F execute) {
  workers = std::min(rows, workers);
  if (workers == 1) { execute(0, rows); return; }
#ifdef __APPLE__
  parallel_range(rows, execute, (rows+workers-1)/workers);
#else
  std::vector<std::jthread> pool;
  for (size_t t=1; t<workers; ++t)
    pool.emplace_back(execute, rows*t/workers, rows*(t+1)/workers);
  execute(0, rows/workers);
#endif
}

inline V read3(const double* a) { return {a[0], a[1], a[2]}; }
inline void write3(double* a, V v) { a[0]=v.x; a[1]=v.y; a[2]=v.z; }

inline int wrap(int i, int n) { return i<0 ? i+n : i>=n ? i-n : i; }

// Roma's three-point regularized delta. Compute the side weights from the
// zeroth and first moment conditions (unit sum and centroid at the marker).
struct Delta {
  static constexpr int count = 3;
  int index[3];
  double w[3];
  Delta(double x, int n) {
    if (!(std::abs(x) < 1e12)) throw std::runtime_error("invalid marker coordinate");
    x -= n*std::floor(x/n);
    const int j = int(std::floor(x+0.5));
    const double r = x-j;
    const double centre = (1.+std::sqrt(1.-3.*r*r))/3.;
    // The smaller side weight can round slightly below zero near |r|=1/2.
    const double small = std::max(0., 0.5*(1.-centre-std::abs(r)));
    w[0] = small + std::max(-r,0.);
    w[2] = small + std::max(r,0.);
    w[1] = 1.-(w[0]+w[2]);
    // A single homogeneous periodic span plane can receive all three weights.
    for (int k=0; k<3; ++k) index[k] = (j+k-1+n)%n;
  }
};

// Piecewise-linear hat. Skip zero weights and combine a homogeneous span
// into one contribution. Wrap the integer base only, keeping the fraction.
struct LinearDelta {
  int count, index[2];
  double w[2];
  LinearDelta(double x, int n) {
    if (!(std::abs(x) < 1e12)) throw std::runtime_error("invalid marker coordinate");
    const double left = std::floor(x);
    const double r = x-left;
    const int j = wrap(int(std::int64_t(left)%n),n);
    index[0] = r==1. ? wrap(j+1,n) : j;
    index[1] = wrap(j+1,n);
    count = n>1 && r>0. && r<1. ? 2 : 1;
    w[1] = count==2 ? r : 0.;
    w[0] = 1.-w[1];
  }
};

// Five-point C3 kernel of Bao et al., arXiv:1505.07529, Sec. 2.1.
// The four discrete moments leave the central weight t undetermined.
// Write the outer and inner pairs as sums and differences, then solve
// for t by matching the squared norm at a half-cell displacement.
struct BaoDelta {
  int count, index[5];
  double w[5];
  BaoDelta(double x, int n) {
    if (!(std::abs(x) < 1e12)) throw std::runtime_error("invalid marker coordinate");
    if (n == 1) { count = 1; index[0] = 0; w[0] = 1.; return; }
    const double middle = std::floor(x + .5);
    const int j = wrap(int(std::int64_t(middle)%n), n);
    const double r = x-middle;
    const double K = (38.-std::sqrt(69.))/60.;
    const double half = (9.-4.*K)/16.;
    const double norm = 2.*(half*half+(.5-half)*(.5-half));
    const double m2 = r*r+K, m3 = r*(r*r+3.*K);
    const double inner = (4.-m2)/3., outer = (m2-1.)/3.;
    const double odd1 = (4.*r-m3)/3., odd2 = (m3-r)/6.;
    // The two sums are inner-4t/3 and outer+t/3. Differences do not depend on t.
    constexpr double a = 35./18.;
    const double b = (5.*m2-17.)/9.;
    const double c = .5*(inner*inner+outer*outer+odd1*odd1+odd2*odd2)-norm;
    const double t = (std::sqrt(b*b-4.*a*c)-b)/(2.*a);
    const double s1 = inner-4.*t/3., s2 = outer+t/3.;
    w[0] = std::max(0.,.5*(s2-odd2));
    w[1] = .5*(s1-odd1);
    w[3] = .5*(s1+odd1);
    w[4] = std::max(0.,.5*(s2+odd2));
    w[2] = 1.-((w[0]+w[4])+(w[1]+w[3]));
    count = 5;
    for (int k=0; k<5; ++k) index[k] = wrap(j+k-2,n);
  }
};

// Sparse scratch space. The projection only touches the support of the markers.
// Keep backups separate from velocities to keep the repeated gathers compact.
struct Node {
  V u;
  double inverse_rho;
  double coverage;
  int site;
};
struct Backup {
  double f[Q];
  V u;
};
template<int size>
struct Marker {
  int nodes[size], count;
  double weights[size];
  V target, impulse, change;
  double area, scale;
  V slip(const std::vector<Node>& nodes_data) const {
    V u{};
    for (int k=0; k<count; ++k) u = u + nodes_data[nodes[k]].u*weights[k];
    return target-u;
  }
};

class Flow {
  friend class Refinement;  // optional controller, uniform layout and stepping unchanged
  const int nx, ny, nz, workers, iterations;
  const Index n;
  const bool periodic, channel, recursive, hybrid;
  const V freestream;
  V stream;
  const double tau, cs2, cw2;
  double keep_bulk=0.;  // adjustable only inside a closed 3-D wall
  std::vector<double> current, candidate;
  std::vector<V> streamed;  // WALE only. Immutable throughout repeated wall trials.
  // The HRR observable is committed atomically with the populations. Sharp
  // trials stage a sparse correction to the reusable free-flow predictor.
  std::vector<double> beta, predicted_beta;
  std::vector<std::pair<int,double>> changed_beta;
  bool predicted = false;
  std::vector<unsigned> errors;
  std::vector<int> slot;
  std::vector<Marker<27>> compact_markers;
  std::vector<Marker<125>> wide_markers;
  template<class Axis> auto& scratch() {
    if constexpr (std::is_same_v<Axis,BaoDelta>) return wide_markers;
    else return compact_markers;
  }
  std::vector<Node> nodes;
  std::vector<Backup> original;
  RadiationOutlet outlet;
  std::unique_ptr<walls::Surface> surface;

  Index site(int x, int y, int z) const { return (Index(x)*ny+y)*nz+z; }

  V channel_inlet(int z) const {
    const double eta = (z+0.5)/nz;
    return {stream.x*(6.*eta*(1.-eta)), 0., 0.};
  }

  // Non-equilibrium extrapolation of the adjacent post-collision state.
  // This sets inlet velocity or outlet density, retaining the other variable.
  void end_plane(Index dest, Index source, bool inlet, int z) {
    double* f = candidate.data();
    const auto [r,u] = macro(f,n,source);
    const V command = channel && inlet ? channel_inlet(z) : stream;
    for (int k=0; k<Q; ++k)
      f[k*n+dest] = f[k*n+source] +
          (equilibrium(k,inlet?r:1.,inlet?command:u) - equilibrium(k,r,u));
    if (recursive)
      third_change(f+source,n,{r,u},{inlet?r:1.,inlet?command:u}).add(f+dest,n);
    f[Q*n+dest] = f[Q*n+source];
  }

  Incoming incoming_row(int x, int y) const {
    Incoming a;
    for (int k=0; k<Q; ++k) {
      const int ax = wrap(x-dir[k][0],nx), ay = wrap(y-dir[k][1],ny);
      a.p[k] = current.data()+n*k+site(ax,ay,0);
    }
    return a;
  }

  template<bool rr, bool coarse=false, bool cavity=false>
  unsigned stream_row(int x, int y) {
    const Incoming a = incoming_row(x,y);
    double* out = candidate.data()+site(x,y,0);
    unsigned bad = 0;
    for (int z=1; z<nz-1; ++z)
      bad |= collide<rr,coarse,cavity>(a,out,n,z,z-1,z+1,tau,cs2,keep_bulk);
    if (channel) {
      // Half-way bounce back on every link leaving the domain. A diagonal
      // reflects back to its own site, including its original x and y.
      Incoming bottom = a, top = a;
      for (int k=1; k<Q; ++k) {
        const int opposite = k + ((k & 1) ? 1 : -1);
        const double* reflected = current.data()+n*opposite+site(x,y,0);
        if (dir[k][2]>0) bottom.p[k] = reflected;
        if (dir[k][2]<0) top.p[k] = reflected;
      }
      bad |= collide<rr>(bottom,out,n,0,0,1,tau,cs2);
      bad |= collide<rr>(top,out,n,nz-1,nz-2,nz-1,tau,cs2);
    } else {
      bad |= collide<rr,coarse,cavity>(a,out,n,0,nz-1,1,tau,cs2,keep_bulk);
      bad |= collide<rr,coarse,cavity>(a,out,n,nz-1,nz-2,0,tau,cs2,keep_bulk);
    }
    return bad;
  }

  // The sharp-wall correction extends one cell beyond the cuts. The
  // adjacent interior stress can therefore change even at a legal minimum
  // clearance. Reconstruct both end planes from the final interior state.
  void wale_ends() {
    if (periodic) return;
    for (int y=0; y<ny; ++y) for (int z=0; z<nz; ++z) {
      end_plane(site(0,y,z),site(1,y,z),true,z);
      if (!outlet.enabled()) end_plane(site(nx-1,y,z),site(nx-2,y,z),false,z);
    }
    if (outlet.enabled()) outlet.reconstruct(candidate.data(),n,recursive);
  }

  template<bool rr, bool blend=false>
  unsigned wale_row(int x, int y) {
    const Incoming a = incoming_row(x,y);
    auto row = [&](int i, int j) { return streamed.data()+site(wrap(i,nx),wrap(j,ny),0); };
    const V *xp=row(x+1,y), *xm=row(x-1,y), *yp=row(x,y+1), *ym=row(x,y-1), *u=row(x,y);
    const Index start = site(x,y,0);
    double* out = candidate.data()+start;
    unsigned bad=0;
    for (int z=0; z<nz; ++z) {
      const int zm=wrap(z-1,nz), zp=wrap(z+1,nz);
      const V gradient[]={(xp[z]-xm[z])*.5,(yp[z]-ym[z])*.5,(u[zp]-u[zm])*.5};
      double* weight=blend ? predicted_beta.data()+start+z : nullptr;
      if (wale::relax<rr,blend>(a,out,n,z,zm,zp,tau,cw2,gradient,weight) &&
          !(surface && surface->provisional(int(start+z)))) bad=1;
    }
    return bad;
  }

  void predict_wale() {
    const size_t rows = size_t(periodic ? nx : nx-2)*ny;
    // Use this step's streamed velocities, not a previous accepted or
    // guessed fluid state. The worker barrier precedes every stencil read.
    run_workers(rows,workers,[&](size_t begin, size_t end) {
      for (size_t j=begin; j<end; ++j) {
        const int x = int(j/ny)+(periodic?0:1), y=int(j%ny);
        const Incoming a = incoming_row(x,y);
        const Index start = site(x,y,0);
        for (int z=0; z<nz; ++z) {
          V u = wale::velocity(a,z,wrap(z-1,nz),wrap(z+1,nz));
          // All former cut and solid sites are replaced before acceptance.
          // Do not let a provisional pull across a wall poison a stencil.
          if (!(norm2(u)<speed_limit2()) && surface && surface->provisional(int(start+z)))
            u = {};
          streamed[start+z] = u;
        }
        if (!periodic && x==1) std::fill_n(streamed.data()+site(0,y,0),nz,stream);
        if (!periodic && x==nx-2 && !outlet.enabled())
          std::copy_n(streamed.data()+start,nz,streamed.data()+site(nx-1,y,0));
      }
    });
    if (outlet.enabled()) outlet.propagate(current.data(),n,streamed.data());
    run_workers(rows,workers,[&](size_t begin, size_t end) {
      for (size_t j=begin; j<end; ++j) {
        const int x=int(j/ny)+(periodic?0:1), y=int(j%ny);
        errors[j] = hybrid ? wale_row<true,true>(x,y) :
                    recursive ? wale_row<true>(x,y) : wale_row<false>(x,y);
      }
    });
    if (std::find(errors.begin(),errors.begin()+rows,1u) != errors.begin()+rows)
      throw std::runtime_error("WALE predictor outside low-Mach limits. Inspect dt/dx, grid resolution and loads");
    if (!surface) wale_ends();
    predicted = true;
  }

  void predict() {
    if (cw2>0.) return predict_wale();
    const size_t rows = size_t(periodic ? nx : nx-2)*ny;
    run_workers(rows,workers,[&](size_t begin, size_t end) {
      for (size_t j=begin; j<end; ++j) {
        const int x = int(j/ny)+(periodic?0:1), y = int(j%ny);
        if (keep_bulk==0.)
          errors[j] = recursive ? stream_row<true>(x,y) : stream_row<false>(x,y);
        else
          errors[j] = recursive ? stream_row<true,false,true>(x,y) : stream_row<false,false,true>(x,y);
        if (!periodic && (x==1 || (x==nx-2 && !outlet.enabled()))) {
          const int bx = x==1 ? 0 : nx-1;
          for (int z=0; z<nz; ++z) end_plane(site(bx,y,z),site(x,y,z),x==1,z);
        }
      }
    });
    if (std::find(errors.begin(),errors.begin()+rows,1u) != errors.begin()+rows)
      throw std::runtime_error("LES predictor outside low-Mach limits. Inspect dt/dx, grid resolution and loads");
    if (outlet.enabled()) outlet.update(current.data(),candidate.data(),n,recursive);
    predicted = true;
  }

  int touch(int id) {
    if (slot[id] >= 0) return slot[id];
    const auto [r,u] = macro(candidate.data(),n,id);
    const int k = int(nodes.size());
    nodes.push_back({u,1./r,0.,id});
    Backup b;
    for (int q=0; q<Q; ++q) b.f[q] = candidate[q*n+id];
    b.u = u;
    original.push_back(b);
    slot[id] = k;
    return k;
  }

  template<class Axis, int size>
  void stencil(Marker<size>& m, V p) {
    constexpr bool linear = std::is_same_v<Axis,LinearDelta>;
    constexpr double margin = std::is_same_v<Axis,BaoDelta> ? 2.5 : 1.5;
    static_assert(size >= (std::is_same_v<Axis,BaoDelta> ? 125 : 27));
    if (!periodic && !(linear ? p.x>=1. && p.x<=nx-2. : p.x>margin && p.x<nx-1.-margin))
      throw std::runtime_error("marker support reaches an open boundary");
    if (channel && !(linear ? p.z>=0. && p.z<=nz-1. : p.z>margin-1. && p.z<nz-margin))
      throw std::runtime_error("marker support reaches a channel wall");
    const Axis x(p.x,nx), y(p.y,ny), z(p.z,nz);
    int k = 0;
    for (int a=0; a<x.count; ++a)
      for (int b=0; b<y.count; ++b)
        for (int c=0; c<z.count; ++c, ++k) {
          const int s = touch(int(site(x.index[a],y.index[b],z.index[c])));
          const double weight = x.w[a]*y.w[b]*z.w[c];
          m.nodes[k] = s;
          m.weights[k] = weight;
          nodes[s].coverage += weight*m.area;
        }
    m.count = k;
  }

  // Multi-direct forcing with area-weighted row normalization.
  // J maps node velocities to marker velocities. Spread impulses by J^T.
  // For M = J diag(1/rho) J^T, the update is
  // dI = diag(area / (M area)) (U_wall - J u).
  // The area normalization accounts for overlapping marker supports.
  template<int size>
  void project(std::vector<Marker<size>>& markers, double* reactions, double* info) {
    double area = 0., initial = 0.;
    for (auto& m : markers) {
      double sum = 0.;
      for (int k=0; k<m.count; ++k) {
        const auto& a = nodes[m.nodes[k]];
        sum += m.weights[k]*a.coverage*a.inverse_rho;
      }
      m.scale = m.area/sum;
      if (!(m.scale>0. && std::isfinite(m.scale)))
        throw std::runtime_error("invalid marker quadrature");
      area += m.area;
    }
    if (!std::isfinite(area)) throw std::runtime_error("non-finite total area");
    for (int pass=0; pass<iterations; ++pass) {
      for (auto& m : markers) {
        const V slip = m.slip(nodes);
        if (pass==0) initial += m.area*norm2(slip);
        m.change = slip*m.scale;
        m.impulse = m.impulse+m.change;
      }
      for (const auto& m : markers) {
        for (int k=0; k<m.count; ++k) {
          auto& a = nodes[m.nodes[k]];
          a.u = a.u + m.change*(a.inverse_rho*m.weights[k]);
        }
      }
    }
    double rms = 0., peak = 0., body_work = 0., kinetic_change = 0.;
    for (size_t j=0; j<markers.size(); ++j) {
      const auto& m = markers[j];
      const double slip2 = norm2(m.slip(nodes));
      rms += m.area*slip2;
      peak = std::max(peak,slip2);
      write3(reactions+3*j,m.impulse*(-1.));
      body_work -= m.impulse.x*m.target.x + m.impulse.y*m.target.y + m.impulse.z*m.target.z;
    }
    // Exact equilibrium difference transports the projected impulse, keeping
    // non-equilibrium stress and density. Backups permit another geometry trial.
    for (size_t j=0; j<nodes.size(); ++j) {
      const auto& a = nodes[j];
      const double r = 1./a.inverse_rho;
      const V old = original[j].u;
      if (!valid(r,a.u)) throw std::runtime_error("immersed correction outside low-Mach limits");
      kinetic_change += 0.5*r*(norm2(a.u)-norm2(old));
      for (int q=0; q<Q; ++q)
        candidate[q*n+a.site] += equilibrium(q,r,a.u)-equilibrium(q,r,old);
      if (recursive)
        third_change(original[j].f,1,{r,old},{r,a.u}).add(candidate.data()+a.site,n);
    }
    info[0] = std::sqrt(rms/area);
    info[1] = std::sqrt(peak);
    info[2] = std::sqrt(initial/area);
    info[3] = double(nodes.size());
    info[4] = kinetic_change;
    info[5] = body_work;
  }

  void reset_support(bool restore) {
    for (size_t j=0; j<nodes.size(); ++j) {
      const int i = nodes[j].site;
      slot[i] = -1;
      if (restore)
        for (int q=0; q<Q; ++q) candidate[q*n+i] = original[j].f[q];
    }
    nodes.clear();
    original.clear();
  }

 public:
  Flow(int x, int y, int z, int boundary, int threads, int ib_iterations,
       double tau0, double cs, V velocity, bool start_at_rest, bool recursive_, double cw=0.,
       bool hybrid_=false)
      : nx(x), ny(y), nz(z), workers(threads), iterations(ib_iterations),
        n(grid_size(x,y,z)), periodic(boundary==Periodic), channel(boundary==Channel),
        recursive(recursive_), hybrid(hybrid_), freestream(velocity),
        stream(start_at_rest? V{} : velocity), tau(tau0), cs2(cs*cs), cw2(cw*cw),
        current(n*fields), candidate(n*fields), streamed(cw2>0.?n:0),
        beta(hybrid?n:0), predicted_beta(hybrid?n:0), errors(size_t(x)*y), slot(n,-1),
        outlet(boundary==Radiation,x,y,z,velocity.x) {
    for (int q=0; q<Q; ++q) {
      double* f = current.data()+n*q;
      if (channel && !start_at_rest) {
        for (int k=0; k<nz; ++k) f[k] = equilibrium(q,1.,channel_inlet(k));
        for (Index i=nz; i<n; i+=nz) std::copy_n(f,nz,f+i);
      } else {
        std::fill_n(f,n,equilibrium(q,1.,stream));
      }
    }
    // A pure axial equilibrium, including the parabolic profile, has no
    // mixed cubic moments. A prescribed cross-flow can have nonzero ones.
    if (recursive && !channel && (stream.y!=0. || stream.z!=0.)) {
      const Third t(1.,stream);
      for (Index i=0; i<n; ++i) t.add(current.data()+i,n);
    }
  }

  void initialize(const double* u, const double* rho) {
    if (surface) throw std::runtime_error("initialize before attaching the surface");
    for (Index i=0; i<n; ++i) {
      const V v = read3(u+3*i);
      const double r = rho ? rho[i] : 1.;
      if (!valid(r,v)) throw std::runtime_error("initial field outside low-Mach limits");
      for (int q=0; q<Q; ++q) candidate[q*n+i] = equilibrium(q,r,v);
      if (recursive) Third(r,v).add(candidate.data()+i,n);
      candidate[Q*n+i] = 0.;
    }
    if (hybrid) std::fill(predicted_beta.begin(),predicted_beta.end(),0.);
    commit();
  }

  template<class Axis=Delta>
  void trial(double inflow, double gust, size_t count, const double* positions, const double* velocities,
             const double* areas, double* forces, double* info) {
    if (surface) throw std::runtime_error("attached surface requires trial_surface");
    reset_support(predicted);
    if (!predicted) {
      stream = freestream*inflow;
      stream.z += gust;
      predict();
    }
    if (!count) { std::fill_n(info,6,0.); return; }
    auto& markers = scratch<Axis>();
    markers.resize(count);
    for (size_t i=0; i<count; ++i) {
      auto& m = markers[i];
      m.target = read3(velocities+3*i);
      m.impulse = {};
      m.area = areas[i];
      if (!(m.area>0. && std::isfinite(m.area) && valid(1.,m.target)))
        throw std::runtime_error("invalid marker area or velocity");
      stencil<Axis>(m,read3(positions+3*i));
    }
    project(markers,forces,info);
  }

  void set_surface(int count, const double* x, int nf, const std::int64_t* faces,
                   int np, const std::int64_t* pairs, double* info, bool interior=false, bool volume=false,
                   double bulk_tau=1.) {
    if (interior && cw2>0.) throw std::invalid_argument("WALE requires an exterior sharp wall");
    if (!(bulk_tau>.5 && bulk_tau<=1.) || (bulk_tau!=1. && !(interior && volume)))
      throw std::invalid_argument("adjustable bulk relaxation requires a sealed volume and 0.5 < tau <= 1");
    if (interior && (!periodic || ny==1))
      throw std::invalid_argument("interior needs a closed 3-D wall on a periodic background");
    if (predicted || surface) throw std::runtime_error("cannot attach a surface now");
    auto ready = std::make_unique<walls::Surface>(walls::Grid(nx,ny,nz),count,x,nf,faces,np,pairs,interior,volume);
    reset_support(false);
    ready->initialize(current.data(),info);
    surface = std::move(ready);
    keep_bulk = 1.-1./bulk_tau;
  }
  void trial_surface(double inflow, double gust, const double* x, const double* u,
                     double* force, double* info) {
    if (!surface) throw std::runtime_error("call set_surface first");
    surface->reset(candidate.data(),slot.data(),predicted);
    if (!predicted) {
      stream = freestream*inflow;
      stream.z += gust;
      predict();
      surface->prepare(current.data(),candidate.data());
    }
    if (hybrid) {
      changed_beta.clear();
      surface->apply<true,true>(current.data(),candidate.data(),slot.data(),tau,cs2,x,u,force,info,
                                keep_bulk,cw2,streamed.data(),&changed_beta);
    } else if (recursive)
      surface->apply<true>(current.data(),candidate.data(),slot.data(),tau,cs2,x,u,force,info,
                           keep_bulk,cw2,streamed.data());
    else
      surface->apply<false>(current.data(),candidate.data(),slot.data(),tau,cs2,x,u,force,info,
                            keep_bulk,cw2,streamed.data());
    if (cw2>0.) wale_ends();
  }
  void solid_mask(std::uint8_t* out) const {
    if (surface) surface->mask(out);
    else std::fill_n(out,n,std::uint8_t(0));
  }
  void surface_history(double* data, size_t size, int restore) {
    if (!surface) throw std::runtime_error("no surface history");
    surface->history(data,size,restore!=0);
  }

  // Only accepted time levels are exposed through output and checkpoint.
  void commit() noexcept {
    current.swap(candidate);
    if (hybrid) {
      for (const auto& [id,value] : changed_beta) predicted_beta[id]=value;
      // End-plane populations are reconstructed after collision. There is
      // no independent stress blend at either imposed boundary.
      if (!periodic) {
        const Index end=Index(ny)*nz;
        std::fill_n(predicted_beta.data(),end,0.);
        std::fill_n(predicted_beta.data()+n-end,end,0.);
      }
      beta.swap(predicted_beta);
    }
    if (surface) surface->commit();
    predicted = false;
  }
  void rollback() noexcept { predicted = false; }
  void read_site(Index id, double* u, double* r, double* sgs) const noexcept {
    const auto a = macro(current.data(),n,id);
    write3(u,a.u);
    *r = a.rho;
    *sgs = current[Q*n+id];
  }
  void output(double* u, double* r, double* sgs) const noexcept {
    for (Index i=0; i<n; ++i)
      read_site(i,u+3*i,r+i,sgs+i);
  }
  bool probes(size_t count, const std::int64_t* indices, double* u,
              double* r, double* sgs) const noexcept {
    for (size_t j=0; j<count; ++j) {
      const auto x = indices[3*j], y = indices[3*j+1], z = indices[3*j+2];
      if (x<0 || x>=nx || y<0 || y>=ny || z<0 || z>=nz) return false;
      read_site(site(int(x),int(y),int(z)),u+3*j,r+j,sgs+j);
    }
    return true;
  }
  void checkpoint(double* out) const { std::copy(current.begin(),current.end(),out); }
  void hrr_weights(double* values, bool restore) {
    if (!hybrid) throw std::runtime_error("HRR weights require a defect blend");
    if (!restore) {
      std::copy(beta.begin(),beta.end(),values);
      return;
    }
    const Index end=periodic?0:Index(ny)*nz;
    std::vector<std::uint8_t> excluded(surface?n:0);
    if (surface) surface->mask(excluded.data());
    for (Index i=0; i<n; ++i) {
      const bool inactive=i<end || i>=n-end || (surface && excluded[i]);
      if (!(values[i]>=0. && values[i]<=1.) || (inactive && values[i]!=0.))
        throw std::runtime_error("invalid checkpoint HRR weights");
    }
    std::copy_n(values,n,beta.data());
  }
  void restore(const double* in) {
    for (Index i=0; i<n; ++i) {
      const auto a = macro(in,n,i);
      if (!valid(a.rho,a.u) || !(in[Q*n+i]>=0. && std::isfinite(in[Q*n+i])))
        throw std::runtime_error("invalid checkpoint state");
    }
    std::copy_n(in,current.size(),current.data());
    predicted = false;
  }
};
}  // namespace les

#include "refinement.h"

// Private C ABI for astra_les.py. Only the allocating/preparing calls can fail.
// The error string is per calling thread. C++ exceptions never cross the ABI.
template<class F> const char* attempt(F execute) noexcept {
  try { execute(); return nullptr; }
  catch (const std::exception& e) {
    static thread_local char text[512];
    std::snprintf(text,sizeof(text),"%s",e.what());
    return text;
  }
  catch (...) { return "unknown LES error"; }
}

extern "C" {
using les::Flow;
int astra_les_abi() { return 4; }
// Optional boundary mode. Earlier ABI 4 builds accepted only 0 and 1.
int astra_les_channel() { return les::Channel; }
int astra_les_radiation() { return les::Radiation; }
const char* astra_les_create_mode(Flow** f, int nx, int ny, int nz, int boundary, int threads,
                                  int iters, double tau, double cs, const double* u, int ramp,
                                  int recursive) {
  return attempt([&] {
    if (boundary<les::Open || boundary>les::Radiation)
      throw std::invalid_argument("unknown LES boundary");
    if (recursive!=0 && recursive!=1) throw std::invalid_argument("unknown LES collision");
    *f = new Flow(nx,ny,nz,boundary,threads,iters,tau,cs,les::read3(u),ramp,recursive);
  });
}
const char* astra_les_create(Flow** f, int nx, int ny, int nz, int boundary, int threads,
                             int iters, double tau, double cs, const double* u, int ramp) {
  return astra_les_create_mode(f,nx,ny,nz,boundary,threads,iters,tau,cs,u,ramp,0);
}
static const char* create_wale(Flow** f, int nx, int ny, int nz, int boundary, int threads,
                               int iters, double tau, double cs, const double* u, int ramp,
                               int recursive, double cw, bool hybrid) {
  return attempt([&] {
    if (boundary!=les::Open && boundary!=les::Periodic && boundary!=les::Radiation)
      throw std::invalid_argument("WALE requires an open, periodic or radiation grid");
    if (recursive!=0 && recursive!=1) throw std::invalid_argument("unknown LES collision");
    if (!(cs==0. && cw>0. && cw<=1. && cw*cw>0.))
      throw std::invalid_argument("WALE requires cs=0 and 0 < cw <= 1 with representable square");
    if (hybrid && !recursive)
      throw std::invalid_argument("defect HRR requires recursive collision");
    *f = new Flow(nx,ny,nz,boundary,threads,iters,tau,cs,les::read3(u),ramp,recursive,cw,hybrid);
  });
}
const char* astra_les_create_wale(Flow** f, int nx, int ny, int nz, int boundary, int threads,
                                 int iters, double tau, double cs, const double* u, int ramp,
                                 int recursive, double cw) {
  return create_wale(f,nx,ny,nz,boundary,threads,iters,tau,cs,u,ramp,recursive,cw,false);
}
const char* astra_les_create_hrr(Flow** f, int nx, int ny, int nz, int boundary, int threads,
                                int iters, double tau, double cs, const double* u, int ramp,
                                int recursive, double cw) {
  return create_wale(f,nx,ny,nz,boundary,threads,iters,tau,cs,u,ramp,recursive,cw,true);
}
const char* astra_les_hrr_weights(Flow* f, double* values, int restore) {
  return attempt([&] { f->hrr_weights(values,restore!=0); });
}
void astra_les_destroy(Flow* f) { delete f; }
const char* astra_les_init(Flow* f, const double* u, const double* r) {
  return attempt([&] { f->initialize(u,r); });
}
const char* astra_les_trial(Flow* f, double inflow, double gust, size_t n, const double* x, const double* u,
                            const double* a, double* force, double* info) {
  return attempt([&] { f->trial(inflow,gust,n,x,u,a,force,info); });
}
const char* astra_les_trial_linear(Flow* f, double inflow, double gust, size_t n, const double* x,
                                   const double* u, const double* a, double* force, double* info) {
  return attempt([&] { f->trial<les::LinearDelta>(inflow,gust,n,x,u,a,force,info); });
}
const char* astra_les_trial_bao5(Flow* f, double inflow, double gust, size_t n, const double* x,
                                 const double* u, const double* a, double* force, double* info) {
  return attempt([&] { f->trial<les::BaoDelta>(inflow,gust,n,x,u,a,force,info); });
}
const char* astra_les_set_surface(Flow* f, int n, const double* x, int nf, const std::int64_t* faces,
                                  int np, const std::int64_t* pairs, double* info) {
  return attempt([&] { f->set_surface(n,x,nf,faces,np,pairs,info); });
}
const char* astra_les_set_cavity(Flow* f, int n, const double* x, int nf, const std::int64_t* faces,
                                  double* info) {
  return attempt([&] { f->set_surface(n,x,nf,faces,0,nullptr,info,true); });
}
const char* astra_les_set_cavity_volume(Flow* f, int n, const double* x, int nf, const std::int64_t* faces,
                                        double* info, double bulk_tau) {
  return attempt([&] { f->set_surface(n,x,nf,faces,0,nullptr,info,true,true,bulk_tau); });
}
const char* astra_les_trial_surface(Flow* f, double inflow, double gust, const double* x,
                                    const double* u, double* force, double* info) {
  return attempt([&] { f->trial_surface(inflow,gust,x,u,force,info); });
}
void astra_les_solid_mask(Flow* f, std::uint8_t* out) { f->solid_mask(out); }
const char* astra_les_surface_history(Flow* f, double* data, size_t size, int restore) {
  return attempt([&] { f->surface_history(data,size,restore); });
}
void astra_les_commit(Flow* f) { f->commit(); }
void astra_les_rollback(Flow* f) { f->rollback(); }
void astra_les_fields(Flow* f, double* u, double* r, double* sgs) { f->output(u,r,sgs); }
int astra_les_probes(Flow* f, size_t count, const std::int64_t* indices,
                     double* u, double* r, double* sgs) {
  return f->probes(count,indices,u,r,sgs);
}
void astra_les_checkpoint(Flow* f, double* out) { f->checkpoint(out); }
const char* astra_les_restore(Flow* f, const double* in) {
  return attempt([&] { f->restore(in); });
}

// Optional two-level module. All pointers are owned by a single RefinedFlow.
using les::Refinement;
int astra_les_refine_abi() { return 4; }
const char* astra_les_refine(Refinement** box, Flow* fine, Flow* coarse,
                             int nx, int ny, int nz, int x, int y, int z) {
  return attempt([&] { *box = new Refinement(*fine,*coarse,{nx,ny,nz},{x,y,z}); });
}
void astra_les_refine_free(Refinement* box) { delete box; }
void astra_les_refine_reset(Refinement* box) { box->reset(); }
size_t astra_les_refine_history_size(Refinement* box) { return box->history_size(); }
const char* astra_les_refine_history(Refinement* box, double* a, size_t size, int restore) {
  return attempt([&] { box->history(a,size,restore); });
}
const char* astra_les_refine_init(Refinement* box, const double* u, const double* r,
                                  double speed, double density) {
  return attempt([&] { box->initialize(u,r,speed,density); });
}
void astra_les_refine_commit(Refinement* box, int second) { box->commit(second); }
const char* astra_les_refine_predict(Refinement* box, double ramp, double gust) {
  return attempt([&] { box->coarse_prediction(ramp,gust); });
}
const char* astra_les_refine_step(Refinement* box, int second, double* stats, size_t length) {
  return attempt([&] { box->fine_prediction(second,stats,length); });
}
int astra_les_refine_read(Refinement* box, int odd, size_t count, const std::int64_t* sites,
                          double* u, double* r, double* sgs) {
  return box->read(odd,count,sites,u,r,sgs);
}
const char* astra_les_refine_integrals(Refinement* box, int odd, double* sums) {
  return attempt([&] { box->integrals(odd,sums); });
}
const char* astra_les_refine_extrema(Refinement* box, int odd, double* maxima) {
  return attempt([&] { box->extrema(odd,maxima); });
}
}
