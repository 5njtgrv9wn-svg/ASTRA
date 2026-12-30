// Exterior-only, moving interpolated bounce back. All quantities use lattice units.
// The candidate only overwrites sites affected by the wall. The regular predictor
// is reusable across FSI iterations, including trials with different active sites.
#pragma once
#include "skin.h"
#include "wale.h"
#include <memory>
#include <utility>

namespace les::walls {

class Surface {
  using Pop = std::array<double,Q>;
  struct Record {
    int site, cut, seed, open;
    double before[fields];  // predictor including SGS viscosity
  };

  const Topology mesh;
  const bool volume_mass;
  const Grid& grid;
  std::shared_ptr<Geometry> committed, trial;
  std::vector<Record> records;
  std::vector<V> velocity;
  std::vector<V> corrected;  // WALE velocities for the trial's modified incoming populations
  std::vector<Pop> refill, released;
  std::vector<double> reflections, previous;
  double reference = 1., cavity_density = 1.;

  static void blank(double* f, Index n, int id) {
    for (int q=0; q<Q; ++q) f[q*n+id] = equilibrium(q,1.,{});
    f[Q*n+id]=0.;
  }
  void geometry(const double* x, const double* u) {
    bool identical = true, repeat = bool(trial);
    for (int j=0; j<mesh.vertices; ++j) {
      const V p = xyz(x+3*j), before = committed->x[j];
      const V d = p-before;
      if (!(std::abs(d.x)<.5 && std::abs(d.y)<.5 && std::abs(d.z)<.5))
        throw std::runtime_error("surface displacement must be less than half a cell per axis per step");
      identical = identical && d.x==0. && d.y==0. && d.z==0.;
      repeat = repeat && p.x==trial->x[j].x && p.y==trial->x[j].y && p.z==trial->x[j].z;
      velocity[j] = xyz(u+3*j);
      if (!valid(1.,velocity[j])) throw std::runtime_error("invalid surface velocity");
    }
    for (const auto& [i,j] : mesh.pairs)
      if (norm2(velocity[i]-velocity[j])>1.e-22 || std::abs(velocity[i].y)>1.e-11)
        throw std::runtime_error("periodic section requires equal in-plane velocities on paired nodes");
    if (identical) trial=committed;
    else if (!repeat) trial=std::make_shared<Geometry>(mesh,x);
  }

  void remember(int site, int label, const double* f, int* slot) {
    if (slot[site]>=0) return;
    const int index = int(records.size());
    records.push_back({site,label,-1,-1,{}});
    slot[site] = index;
    for (int q=0; q<fields; ++q) records.back().before[q]=f[q*grid.size+site];
  }

  template<bool recursive>
  Pop seed(const double* current, int id, int label, Foot foot, V wall) const {
    // A newly uncovered site belongs near the new wall. Interpolate velocity
    // between the wall and visible surviving donors. Extend density and the
    // retained non-equilibrium part from the same one-sided stencil.
    const auto [i,j,k] = mesh.faces[foot.face];
    const auto& x = trial->x;
    const V delta = grid.point(id)-foot.interpolate(mesh.faces,x.data());
    const V outward = cross(x[j]-x[i],x[k]-x[i]);
    // Rasterization breaks edge ties by a deterministic translation, while
    // closest() uses the unshifted skin. Within that translation only, a
    // newly fluid site can still be just inside the nominal face. Treat it
    // as a contact and use the outward winding, never an inward stencil.
    const double d2 = norm2(delta);
    const bool tied_inside = d2<=trial->tie_shift2 && dot(delta,outward)<0.;
    const double distance = tied_inside ? 0. : std::sqrt(d2);
    const V normal = distance>1.e-10 ? delta : outward;
    const V unit = normal*(1./std::sqrt(norm2(normal)));
    Pop f{};
    V target{};
    double weight=0.;
    for (int q=1; q<Q; ++q) {
      const int other = id+grid.offset[q];
      const double h = dot(unit,direction(q));
      if (h<=1.e-10 || other==id || (label>=0 && trial->cut[label].link[q]>=0) ||
          trial->label(grid,other)==-2 || committed->label(grid,other)==-2) continue;
      const auto [r,u] = macro(current,grid.size,other);
      const double w = h*(q<=6?2.:1.);
      const V local = wall+(u-wall)*(distance/(distance+h));
      target = target+local*(w*r);
      for (int d=0; d<Q; ++d) f[d] += w*current[d*grid.size+other];
      weight += w;
    }
    if (!(weight>0.)) throw std::runtime_error("no exterior donor for an uncovered site. Refine the gap");
    for (double& a : f) a/=weight;
    const auto [r,u] = macro(f.data(),1,0);
    const V v = target*(1./(weight*r));
    if (!valid(r,v)) throw std::runtime_error("invalid refill at moving wall");
    if constexpr (recursive) third_change(f.data(),1,{r,u},{r,v}).add(f.data(),1);
    for (int d=0; d<Q; ++d) f[d] += equilibrium(d,r,v)-equilibrium(d,r,u);
    return f;
  }

  static double weight(int q) { return q<=6?1./18.:1./36.; }
  template<bool recursive>
  static double wall_term(int q, V u, double r) {
    // f_eq(-e,u)-f_eq(e,u). Use the same equilibrium as the collision so a
    // wall translating through a co-moving uniform fluid leaves it uniform.
    if (u.x==0. && u.y==0. && u.z==0.) return 0.;
    double delta = -6.*weight(q)*r*dot(direction(q),u);
    if constexpr (recursive) {
      Pop cubic{};
      Third(r,u).add(cubic.data(),1);
      delta -= 2.*cubic[q];
    }
    return delta;
  }

 public:
  Surface(Grid g, int count, const double* x, int nf, const std::int64_t* faces,
          int np, const std::int64_t* pairs, bool interior=false, bool volume=false)
      : mesh(g,count,nf,faces,np,pairs,interior),volume_mass(interior && volume),grid(mesh.grid),
        committed(std::make_shared<Geometry>(mesh,x)),velocity(count) {}

  void mask(std::uint8_t* out) const {
    std::fill_n(out,grid.size,std::uint8_t(0));
    for (int site : committed->solid) out[site]=1;
  }
  bool provisional(int id) const { return committed->label(grid,id)!=-1; }
  void counts(const Geometry& skin, double* info) const {
    std::fill_n(info,14,0.);
    info[0]=double(skin.cut.size());
    info[1]=double(skin.links.size());
    info[3]=double(skin.solid.size());
    info[6]=skin.volume;
    info[13]=reference;
  }
  void initialize(double* current, double* info) {
    previous.resize(committed->links.size());
    for (int id : committed->solid) blank(current,grid.size,id);
    // For a spatially uniform pressure offset the represented fluid volume
    // must change at the initial density, even when whole cells change status.
    double excess = 0.;
    for (Index i=0; i<grid.size; ++i) excess += macro(current,grid.size,i).rho-1.;
    reference += excess/double(grid.size-Index(committed->solid.size()));
    if (std::abs(reference-1.)<8.*std::numeric_limits<double>::epsilon()) reference=1.;
    counts(*committed,info);
    for (const Cut& cell : committed->cut) for (int d=1; d<Q; ++d) {
      const int k = cell.link[d];
      if (k>=0) previous[k] = current[reverse(d)*grid.size+cell.site];
    }
  }
  void history(double* data, size_t size, bool restore) {
    if (size!=previous.size()+1) throw std::runtime_error("incompatible surface history size");
    if (restore) {
      if (!(data[0]>.5 && data[0]<1.5) ||
          !std::all_of(data+1,data+size,[](double d){ return std::isfinite(d); }))
        throw std::runtime_error("invalid surface history");
      reference=data[0];
      std::copy_n(data+1,previous.size(),previous.data());
    } else {
      data[0]=reference;
      std::copy(previous.begin(),previous.end(),data+1);
    }
  }
  void commit() noexcept {
    committed.swap(trial);
    previous.swap(reflections);
  }
  void reset(double* predictor, int* slot, bool restore) {
    for (const auto& r : records) {
      slot[r.site]=-1;
      if (restore)
        for (int q=0; q<fields; ++q) predictor[q*grid.size+r.site]=r.before[q];
    }
    records.clear();
    refill.clear();
    released.clear();
  }

  // Once per prediction. Outside an interior wall the inactive padding
  // often outnumbers the fluid. Blank it once and keep a sparse undo log
  // for the cut, covered, released and refilled sites in each new trial.
  void prepare(const double* current, double* predictor) {
    if (!mesh.interior) return;
    const Index n = grid.size;
    for (int id : committed->solid) blank(predictor,n,id);
    double excess=0.;
    for (Index i=0; i<n; ++i) if (committed->label(grid,int(i))!=-2)
      excess += macro(current,n,i).rho-reference;
    cavity_density = reference+excess/double(n-Index(committed->solid.size()));
  }

  template<bool recursive, bool hybrid=false>
  void apply(const double* current, double* predictor, int* slot, double tau, double cs2,
             const double* x, const double* u, double* force, double* info, double keep_bulk=0.,
             double cw2=0., const V* streamed=nullptr,
             std::vector<std::pair<int,double>>* changed_beta=nullptr) {
    static_assert(!hybrid || recursive);
    geometry(x,u);
    const auto& skin = *trial;
    const Index n = grid.size;
    counts(skin,info);
    std::fill_n(force,3*mesh.vertices,0.);
    records.reserve((mesh.interior ? 0 : skin.solid.size())+skin.cut.size());
    if (!mesh.interior) for (int id : skin.solid) remember(id,-2,predictor,slot);
    for (int i=0; i<int(skin.cut.size()); ++i) remember(skin.cut[i].site,i,predictor,slot);

    // For a sealed volume the new density sum must be r_bar N' V/V'.
    // Subtract r_bar per gained site below and add r_bar N' (V'-V)/V'
    // here, without subtracting nearly equal extensive masses. The
    // reference law uses unit volume per fluctuation and a fixed datum.
    const double datum = volume_mass ? cavity_density : reference;
    const double swept = mesh.interior ? skin.volume-committed->volume
                                       : committed->volume-skin.volume;
    double balance = volume_mass ? datum*swept*double(n-Index(skin.solid.size()))/skin.volume
                                 : datum*swept;
    V transport{};
    const auto deposit = [&](Foot point, V wall, V impulse, double mass) {
      point.transfer(mesh.faces,force,impulse);
      info[9] += dot(wall,impulse);
      transport = transport+wall*mass;
    };
    // A constant translational equilibrium gives zero net impulse on any
    // closed surface. Subtract it linkwise before distributing loads, then
    // integrate its gauge pressure exactly on the piecewise-linear skin.
    // This prevents a co-moving fluid from applying spurious local tractions
    // to a deformable wall. Geometric closure gives zero net pressure force.
    V average{};
    double area = 0.;
    // Compression changes a cavity's uniform pressure. Integrate its
    // committed mean on the triangles and leave only the nonuniform
    // remainder on the links. This is a force split, not a pressure
    // release. Both volume rules use the same force split.
    const double background = mesh.interior ? cavity_density : reference;
    const double pressure = (background-1.)/3.;
    for (int i=0; i<int(mesh.faces.size()); ++i) {
      const auto [a,b,c] = mesh.faces[i];
      const V n2 = cross(skin.x[b]-skin.x[a],skin.x[c]-skin.x[a]);
      const double size = std::sqrt(norm2(n2));
      const V mean = (velocity[a]+velocity[b]+velocity[c])*(1./3.);
      average=average+mean*size;
      area += size;
      if (pressure!=0.) deposit({i,1./3.,1./3.},mean,n2*(-.5*pressure),0.);
    }
    const V frame = average*(1./area);
    Pop ambient{};
    for (int d=0; d<Q; ++d) ambient[d]=equilibrium(d,background,frame);
    if constexpr (recursive) Third(background,frame).add(ambient.data(),1);

    // Change the active domain at the start of streaming. Report actual
    // momentum added or removed by a change in the control volume as transport.
    // Wall force comes from momentum exchange on the reflecting links.
    if (trial!=committed) {
      for (int id : skin.solid) if (committed->label(grid,id)!=-2) {
        if (mesh.interior) remember(id,-2,predictor,slot);
        const auto [r,v] = macro(current,n,id);
        transport = transport-v*r;
        balance -= r-datum;
        info[4] += 1.;
      }
      for (int id : committed->solid) {
        const int label = skin.label(grid,id);
        if (label==-2) continue;
        const Foot foot = skin.closest(mesh,id);
        const V wall = foot.interpolate(mesh.faces,velocity.data());
        refill.push_back(seed<recursive>(current,id,label,foot,wall));
        const auto [r,v] = macro(refill.back().data(),1,0);
        transport = transport+v*r;
        balance += r-datum;
        info[5] += 1.;
        // Streaming from this new site also affects its uncut neighbours.
        remember(id,label,predictor,slot);
        records[slot[id]].seed = int(refill.size())-1;
        for (int q=1; q<Q; ++q) {
          const int other = id+grid.offset[q];
          remember(other,skin.label(grid,other),predictor,slot);
        }
      }
    }
    const auto seed_at = [&](int site) {
      const int i = slot[site];
      return i<0?-1:records[i].seed;
    };
    const auto population = [&](int site, int q) {
      const int i = refill.empty()?-1:seed_at(site);
      return i<0?current[q*n+site]:refill[i][q];
    };

    // Linear Bouzidi-Firdaouss-Lallemand bounce back. Use a half-link rule
    // only when the second fluid point for a short link is obstructed.
    reflections.resize(skin.links.size());
    for (const Cut& cell : skin.cut) {
      const int id = cell.site, i = seed_at(id);
      const double r = i<0?macro(current,n,id).rho:macro(refill[i].data(),1,0).rho;
      const int old = committed->label(grid,id);
      for (int d=1; d<Q; ++d) {
        const int k = cell.link[d];
        if (k<0) continue;
        const auto [foot,q] = skin.links[k];
        const int opp = reverse(d);
        const V wall = foot.interpolate(mesh.faces,velocity.data());
        const double f = population(id,d);
        const double delta = wall_term<recursive>(d,wall,r);
        double g;
        if (q>=.5) {
          const double a = 0.5/q;
          g = f+(1.-a)*(population(id,opp)-f)+a*delta;
        } else if (cell.link[opp]<0) {
          g = f+(1.-2.*q)*(population(id-grid.offset[d],d)-f)+delta;
        } else {
          g = f+delta;
          info[2] += 1.;
        }
        // Zhao & Yong's convex time interpolation applied to the two-site
        // boundary. Match by directed lattice link, never by triangle index.
        // If both nodes were fluid, mix the old free propagation with the
        // new reflection. This includes an endpoint being covered now.
        const int prior = old<0?-1:committed->cut[old].link[d];
        if (prior>=0) g = .5*(g+previous[prior]);
        else if (old!=-2 && committed->label(grid,id+grid.offset[d])!=-2)
          g = .5*(g+population(id+grid.offset[d],opp));
        reflections[k] = g;
        balance += g-f;
        const V impulse = direction(d)*((f-ambient[d])+(g-ambient[opp])) +
                          wall*(g-f)-frame*(ambient[opp]-ambient[d]);
        deposit(foot,wall,impulse,g-f);
      }
    }
    if (trial!=committed) for (const auto& cell : committed->cut) {
      // Symmetric release. If both sites are fluid now, blend the last
      // reflection with free propagation from a surviving or refilled site.
      // Transfer exactly the difference from free-stream momentum.
      const int id=cell.site, now=skin.label(grid,id);
      if (now==-2) continue;
      for (int d=1; d<Q; ++d) {
        const int was=cell.link[d];
        if (was<0 || (now>=0 && skin.cut[now].link[d]>=0)) continue;
        const int other=id+grid.offset[d];
        if (skin.label(grid,other)==-2) continue;
        remember(id,now,predictor,slot);
        auto& rec=records[slot[id]];
        if (rec.open==-1) { rec.open=int(released.size()); released.push_back({}); }
        const double dm=.5*(previous[was]-population(other,reverse(d)));
        released[rec.open][reverse(d)]=dm;
        const auto& foot=committed->links[was].foot;
        const V wall=foot.interpolate(mesh.faces,velocity.data());
        deposit(foot,wall,(direction(d)+wall)*dm,dm);
        balance += dm;
      }
    }
    info[7]=balance;
    const double correction = -balance/double(skin.cut.size());
    info[8]=correction*double(skin.cut.size());
    info[10]=transport.x;
    info[11]=transport.y;
    info[12]=transport.z;

    // The boundary error in total mass is removed from rest populations
    // before collision. This operation carries no linear or angular impulse.
    Incoming a;
    Pop f;
    for (int d=0; d<Q; ++d) a.p[d]=&f[d];
    const auto incoming = [&](const Record& rec) {
      const int id=rec.site;
      const Cut* cell = rec.cut<0?nullptr:&skin.cut[rec.cut];
      f[0] = population(id,0)+(cell?correction:0.);
      for (int q=1; q<Q; ++q) {
        const int k = cell?cell->link[reverse(q)]:-1;
        f[q] = k<0?population(id-grid.offset[q],q):reflections[k];
        if (rec.open>=0) f[q]+=released[rec.open][q];
      }
      return cell;
    };

    const int changed = int(records.size());
    if (cw2>0.) {
      // Former solid and cut sites must be blanked, refilled, released or
      // recut. The free predictor may have crossed an old wall here.
      for (const auto& cell : committed->cut) if (slot[cell.site]<0)
        throw std::runtime_error("unresolved WALE wall transition");
      corrected.resize(changed);
      for (int i=0; i<changed; ++i) {
        if (records[i].cut==-2) continue;
        const int id=records[i].site;
        incoming(records[i]);
        const auto state = macro(f.data(),1,0);
        if (!valid(state.rho,state.u)) throw std::runtime_error("WALE wall velocity outside low-Mach limits");
        corrected[i] = state.u;
        // One face ring is sufficient: collision preserves the first
        // moments. The ring also participates in the sparse trial undo.
        for (int d=1; d<=6; ++d) {
          const int other=id+grid.offset[d];
          remember(other,skin.label(grid,other),predictor,slot);
        }
      }
    }

    for (const Record& rec : records) {
      const int id=rec.site;
      if (rec.cut==-2) {
        blank(predictor,n,id);
        if constexpr (hybrid) changed_beta->emplace_back(id,0.);
        continue;
      }
      const Cut* cell = incoming(rec);
      unsigned bad;
      if (cw2>0.) {
        // Intercept the stencil at the actual cut even when the other
        // endpoint is fluid (a wall thinner than one lattice interval).
        struct Sample { V u; double distance; };
        const auto sample = [&](int d) -> Sample {
          const int k = cell ? cell->link[d] : -1;
          if (k>=0) {
            const auto& link = skin.links[k];
            return {link.foot.interpolate(mesh.faces,velocity.data()),link.fraction};
          }
          const int other=id+grid.offset[d], i=slot[other];
          if (i>=0 && records[i].cut==-2) throw std::runtime_error("missing WALE wall link");
          return {i>=0 && i<changed ? corrected[i] : streamed[other],1.};
        };
        const auto derivative = [&](int d) {
          const auto plus=sample(d), minus=sample(d+1);
          const double length=plus.distance+minus.distance;
          if (!(length>1.e-8)) throw std::runtime_error("vanishing WALE stencil. Refine the wall gap");
          return (plus.u-minus.u)*(1./length);
        };
        const V gradient[]={derivative(1),derivative(3),derivative(5)};
        double beta=0.;
        bad = wale::relax<recursive,hybrid>(a,predictor+id,n,0,0,0,tau,cw2,gradient,&beta);
        if constexpr (hybrid) changed_beta->emplace_back(id,beta);
      } else {
        bad = keep_bulk==0. ? collide<recursive>(a,predictor+id,n,0,0,0,tau,cs2)
            : collide<recursive,false,true>(a,predictor+id,n,0,0,0,tau,cs2,keep_bulk);
      }
      if (bad)
        throw std::runtime_error("sharp-wall step outside low-Mach limits. Refine the grid or reduce dt/dx");
    }
  }
};

}  // namespace les::walls
