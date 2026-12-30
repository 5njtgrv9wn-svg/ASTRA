// Rasterize the intersections of a moving triangular skin and the nine
// undirected D3Q19 lattice lines. No voxel-center approximation to the wall.
#pragma once
#include "lattice.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace les::walls {

inline V xyz(const double* a) { return {a[0],a[1],a[2]}; }
inline double dot(V a, V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline V cross(V a, V b) {
  return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
inline double component(V a, int i) { return i==0?a.x:i==1?a.y:a.z; }
inline int reverse(int q) { return q+(q&1?1:-1); }
inline V direction(int q) {
  return {double(dir[q][0]),double(dir[q][1]),double(dir[q][2])};
}

struct Grid {
  int nx,ny,nz;
  Index size;
  int offset[Q]{};

  Grid(int x, int y, int z) : nx(x),ny(y),nz(z),size(Index(x)*y*z) {
    for (int k=0; k<Q; ++k)
      offset[k] = (dir[k][0]*ny+(ny==1?0:dir[k][1]))*nz+dir[k][2];
  }
  int site(int x, int y, int z) const { return (x*ny+y)*nz+z; }
  V point(int site) const { return {double(site/nz/ny),double(site/nz%ny),double(site%nz)}; }
};

struct Triangle { int a,b,c; };
struct Foot {
  int face;
  double b,c;

  V interpolate(const std::vector<Triangle>& faces, const V* v) const {
    const auto [i,j,k] = faces[face];
    return v[i]*(1.-b-c)+v[j]*b+v[k]*c;
  }
  void transfer(const std::vector<Triangle>& faces, double* f, V value) const {
    const auto add = [&](int i, double weight) {
      f[3*i] += value.x*weight;
      f[3*i+1] += value.y*weight;
      f[3*i+2] += value.z*weight;
    };
    const auto [i,j,k] = faces[face];
    add(i,1.-b-c);
    add(j,b);
    add(k,c);
  }
};

struct Topology {
  Grid grid;
  int vertices;
  bool interior;
  std::vector<Triangle> faces;
  std::vector<std::array<int,2>> pairs;
  Topology(Grid g, int count, int nf, const std::int64_t* list, int np,
           const std::int64_t* paired, bool inside=false)
      : grid(g), vertices(count), interior(inside) {
    if (interior && g.ny==1)
      throw std::invalid_argument("the interior requires a closed three-dimensional surface");
    if (count<4 || nf<4 || count>std::numeric_limits<int>::max()/3 ||
        nf>std::numeric_limits<int>::max()/3 ||
        (g.ny==1 ? (np<=0 || np!=count/2 || count%2) : np!=0))
      throw std::invalid_argument("invalid skin or span dimensions");
    const auto index = [&](std::int64_t i) {
      if (i<0 || i>=vertices) throw std::invalid_argument("skin index out of bounds");
      return int(i);
    };
    faces.reserve(nf);
    for (int i=0; i<nf; ++i) {
      Triangle f{index(list[3*i]),index(list[3*i+1]),index(list[3*i+2])};
      // The caller always supplies outward faces of a positive volume.
      // Raster, refill and pressure need the normal *into* active fluid.
      if (interior) std::swap(f.b,f.c);
      faces.push_back(f);
    }
    for (int i=0; i<np; ++i)
      pairs.push_back({index(paired[2*i]),index(paired[2*i+1])});
  }
};

// direction is always from an active node towards the wall. A link crossing
// both faces of a sub-cell thickness gets a separate hit on each fluid side.
struct Link { Foot foot; double fraction; };
struct Cut {
  int site;
  int link[Q];
  explicit Cut(int id) : site(id) { std::fill_n(link,Q,-1); }
};

class Geometry {
  // World-aligned, compact box around the body. The material is never allowed
  // to reach a domain seam, except for an exactly periodic section of span h.
  int base[3], extent[3];
  std::vector<int> index;  // -1: ordinary fluid, -2: solid, >=0: cut index
  struct Hit {
    int box, site, direction;
    Link link;
    int z_first;  // on z lines, first lattice site after intersecting the wall
  };

  int box(int x, int y, int z) const {
    return ((x-base[0])*extent[1]+(y-base[1]))*extent[2]+(z-base[2]);
  }
  int local(const Grid& grid, int id) const {
    const int x = id/grid.nz/grid.ny, y = id/grid.nz%grid.ny, z = id%grid.nz;
    if (x<base[0] || x>=base[0]+extent[0] ||
        y<base[1] || y>=base[1]+extent[1] ||
        z<base[2] || z>=base[2]+extent[2]) return -1;
    return box(x,y,z);
  }

  void bounds(const Grid& grid) {
    const int limits[3] = {grid.nx,grid.ny,grid.nz};
    for (int m=0; m<3; ++m) {
      if (m==1 && grid.ny==1) { base[m]=0; extent[m]=1; continue; }
      double lo = limits[m], hi = 0.;
      for (V p : x) {
        const double a = component(p,m);
        if (!(a>=2.5 && a<=limits[m]-3.5))
          throw std::runtime_error("surface needs 2.5 grid intervals from all outside site planes");
        lo = std::min(lo,a);
        hi = std::max(hi,a);
      }
      base[m] = int(std::floor(lo))-1;
      extent[m] = int(std::floor(hi))+3-base[m];
    }
  }

  // Project along d with d[a] = 1. Every integer pair in the projected
  // triangle is one lattice line. The interpolated coordinate along a gives
  // both the lattice site and its distance to the wall. Cyclic axes preserve
  // orientation, so det is n dot d for the oriented, unnormalized normal.
  void raster(const Grid& grid, int face, V p, V b, V c, V normal, int k,
              std::vector<Hit>& hits) const {
    const int* d = dir[k];
    const int a = d[0]?0:d[1]?1:2, j = (a+1)%3, l = (a+2)%3;
    const double det = dot(normal,direction(k));
    if (det==0.) return;
    const auto coord = [&](V v, int i) { return component(v,i)-d[i]*component(v,a); };
    const double s = coord(p,j), t = coord(p,l);
    const double bs = coord(b,j), bt = coord(b,l), cs = coord(c,j), ct = coord(c,l);
    const int left = int(std::ceil(s+std::min({0.,bs,cs})));
    const int right = int(std::floor(s+std::max({0.,bs,cs})));
    const int low = int(std::ceil(t+std::min({0.,bt,ct})));
    const int high = int(std::floor(t+std::max({0.,bt,ct})));
    for (int u=left; u<=right; ++u) for (int v=low; v<=high; ++v) {
      const double wb = ((u-s)*ct-(v-t)*cs)/det;
      const double wc = (bs*(v-t)-bt*(u-s))/det;
      if (!(wb>=0. && wc>=0. && wb+wc<=1.)) continue;
      const double along = component(p,a)+wb*component(b,a)+wc*component(c,a);
      const int first = int(std::floor(along));
      const double fraction = along-first;
      const bool entering = det<0.;
      const int axis = first+int(!entering);
      int id[3];
      id[a] = axis;
      id[j] = u+d[j]*axis;
      id[l] = v+d[l]*axis;
      if (grid.ny==1) id[1]=0;
      for (int m=0; m<3; ++m)
        if (id[m]<base[m] || id[m]>=base[m]+extent[m])
          throw std::runtime_error("surface intersection outside its bounding box");
      const int slot = box(id[0],id[1],id[2]);
      const int site = grid.site(id[0],id[1],id[2]);
      const Link link{{face,wb,wc},entering?fraction:1.-fraction};
      hits.push_back({slot,site,entering?k:k+1,link,slot+int(entering)});
    }
  }

  bool build(const Topology& mesh, V offset) {
    tie_shift2 = norm2(offset);
    const auto& grid = mesh.grid;
    const int count = extent[0]*extent[1]*extent[2];
    index.assign(count,0);
    solid.clear();
    links.clear();
    cut.clear();
    std::vector<Hit> hits;
    hits.reserve(mesh.faces.size()*4);
    volume = 0.;
    for (int i=0; i<int(mesh.faces.size()); ++i) {
      const auto [u,v,w] = mesh.faces[i];
      const V p = x[u], b = x[v]-p, c = x[w]-p, normal = cross(b,c);
      if (!(norm2(normal)>1.e-28))
        throw std::runtime_error("degenerate triangle in surface");
      const V origin = p-x[0];
      if (grid.ny==1) {
        const V sum = origin*3.+b+c;
        volume += (sum.x*normal.x+sum.z*normal.z)/12.;
      } else volume += dot(origin,normal)/6.;
      for (int q=1; q<Q; q+=2) raster(grid,i,p+offset,b,c,normal,q,hits);
    }
    if (mesh.interior) volume = -volume;
    if (!(volume>0. && std::isfinite(volume)))
      throw std::runtime_error("surface requires positive enclosed volume and outward winding");

    // Winding along z for the material mask, using the very same crossings
    // as the streaming links. No point-in-mesh queries inside the fluid loop.
    for (const Hit& h : hits) {
      if (h.box<0 || h.box>=count) return false;
      if (h.direction==5 || h.direction==6) {
        if (h.z_first>=count) return false;
        index[h.z_first] += h.direction==5?1:-1;
      }
    }
    for (int i=0; i<extent[0]; ++i) for (int j=0; j<extent[1]; ++j) {
      int winding = int(mesh.interior);
      int position = (i*extent[1]+j)*extent[2];
      int cell = grid.site(i+base[0],j+base[1],base[2]);
      for (int z=0; z<extent[2]; ++z,++position,++cell) {
        winding += index[position];
        if (winding<0 || winding>1) return false;
        if (winding) solid.push_back(cell);
        index[position] = -1-winding;
      }
      if (winding!=int(mesh.interior)) return false;
    }

    for (const Hit& h : hits) {
      int& pos = index[h.box];
      if (pos==-2) continue;
      if (pos<0) {
        pos = int(cut.size());
        cut.emplace_back(h.site);
      }
      int& ix = cut[pos].link[h.direction];
      if (ix<0) {
        if (links.size()>=size_t(std::numeric_limits<int>::max()))
          throw std::runtime_error("too many wall links");
        ix = int(links.size());
        links.push_back(h.link);
      } else if (h.link.fraction<links[ix].fraction) links[ix]=h.link;
    }

    // A directed cut must be backed by a solid node or another cut at the
    // far end. This also tests the tie convention at aligned vertices.
    if (links.empty()) throw std::runtime_error("surface intersects no lattice links");
    if (inside) {
      // Only active sites have guaranteed padding from the grid boundary.
      for (int id=0; id<count; ++id) {
        const int pos=index[id];
        if (pos==-2) continue;
        for (int q=1; q<Q; ++q)
          if (index[id+grid.offset[q]]==-2 && (pos<0 || cut[pos].link[q]<0)) return false;
      }
    } else for (int id : solid) for (int q=1; q<Q; ++q) {
      const int adj = label(grid,id+grid.offset[q]);
      if (adj!=-2 && (adj<0 || cut[adj].link[reverse(q)]<0)) return false;
    }
    for (const Cut& cell : cut) for (int q=1; q<Q; ++q) {
      if (cell.link[q]<0) continue;
      const int adj = label(grid,cell.site+grid.offset[q]);
      if (adj!=-2 && (adj<0 || cut[adj].link[reverse(q)]<0)) return false;
    }
    if (mesh.interior) check_connected(grid);
    return true;
  }

  // Each sealed component needs its own mass balance. Fail if a narrow
  // connection disappears on this lattice, even on a moving trial.
  void check_connected(const Grid& grid) const {
    const int start = cut.front().site;
    std::vector<unsigned char> seen(grid.size);
    std::vector<int> queue;
    queue.reserve(grid.size-solid.size());
    queue.push_back(start);
    seen[start] = 1;
    for (size_t head=0; head<queue.size(); ++head) {
      const int id=queue[head], pos=index[id];
      for (int q=1; q<Q; ++q) {
        if (pos>=0 && cut[pos].link[q]>=0) continue;
        const int next=id+grid.offset[q];  // active fluid lies inside the halo
        if (index[next]==-2 || seen[next]) continue;
        seen[next]=1;
        queue.push_back(next);
      }
    }
    if (queue.size()!=grid.size-solid.size())
      throw std::runtime_error("disconnected fluid inside wall. Refine or use separate domains");
  }

 public:
  std::vector<V> x;
  double volume = 0.;
  double tie_shift2 = 0.;  // squared translation used by the accepted raster, in lattice units
  std::vector<int> solid;
  std::vector<Cut> cut;
  std::vector<Link> links;

  bool inside=false;
  int label(const Grid& grid, int id) const {
    if (inside) return id<0 || Index(id)>=grid.size ? -2 : index[id];
    const int pos = local(grid,id);
    return pos<0?-1:index[pos];
  }
  Geometry(const Topology& mesh, const double* points) {
    x.reserve(mesh.vertices);
    for (int i=0; i<mesh.vertices; ++i) x.push_back(xyz(points+3*i));
    for (const auto& [a,b] : mesh.pairs)
      if (!(std::abs(x[a].y+.5)<1.e-9 && std::abs(x[b].y-.5)<1.e-9 &&
            std::abs(x[a].x-x[b].x)<1.e-9 && std::abs(x[a].z-x[b].z)<1.e-9))
        throw std::runtime_error("periodic section requires matching end rings at y=origin_y +/- dx/2");
    bounds(mesh.grid);
    inside=mesh.interior;
    if (inside) {
      // Keep every external site inactive, including the periodic halo.
      base[0]=base[1]=base[2]=0;
      extent[0]=mesh.grid.nx;
      extent[1]=mesh.grid.ny;
      extent[2]=mesh.grid.nz;
    }
    // Deterministic, sub-nanocell tie break for lines through mesh edges.
    // Retry with a different offset if winding or opposing links disagree.
    const V delta{2.179e-10,3.106e-10,4.713e-10};
    if (!build(mesh,delta) && !build(mesh,delta*(-1.75)) &&
        !build(mesh,{7.631e-9,-2.512e-9,3.169e-9}))
      throw std::runtime_error("inconsistent surface crossings. Check winding, closure and self-intersections");
  }


  // Only points whose material status changes need a closest-point query.
  // A point lies closest to a triangle's interior, one of its edges or a vertex.
  Foot closest(const Topology& mesh, int id) const {
    const V p = mesh.grid.point(id);
    Foot result{-1,0.,0.};
    double best = std::numeric_limits<double>::infinity();
    for (int f=0; f<int(mesh.faces.size()); ++f) {
      const auto [i,j,k] = mesh.faces[f];
      const V b = x[j]-x[i], c = x[k]-x[i], r = p-x[i];
      const V n = cross(b,c);
      const double inv = 1./norm2(n);
      const double u = dot(cross(r,c),n)*inv, v = dot(cross(b,r),n)*inv;
      const auto test = [&](double s, double t) {
        const double d = norm2(r-b*s-c*t);
        if (d<best) { best=d; result={f,s,t}; }
      };
      const auto project = [](V a, V edge) { return std::clamp(dot(a,edge)/norm2(edge),0.,1.); };
      if (u>=0. && v>=0. && u+v<=1.) test(u,v);
      else {
        test(project(r,b),0.);
        test(0.,project(r,c));
        const double t = project(r-b,c-b);
        test(1.-t,t);
      }
    }
    return result;
  }
};

}  // namespace les::walls
