// Mesh files of PLAN.md 5.4: reader, checks, index helpers, metrics. All in double.
#pragma once
#include <string>
#include <vector>
#include "arr.h"

struct Block {
  int ni, nj, nk;                 // cells
  int offset;                     // first entry of this block in the cell buffer
  std::vector<double> x, y, z;    // points, i fastest
  int n(int d) const { return d == 0 ? ni : d == 1 ? nj : nk; }
  int pt(int i, int j, int k) const { return i + (ni + 1) * (j + (nj + 1) * k); }
  int cell(int i, int j, int k) const { return offset + (i + 2) + (ni + 4) * ((j + 2) + (nj + 4) * (k + 2)); }
  int stride(int d) const { return d == 0 ? 1 : d == 1 ? ni + 4 : (ni + 4) * (nj + 4); }
  int size() const { return (ni + 4) * (nj + 4) * (nk + 4); }
};

enum BcType { BC_WALL, BC_FARFIELD, BC_SYMMETRY, BC_INFLOW_TOTAL, BC_OUTFLOW_PRESSURE, BC_SLIP_WALL };
const char* bc_name(int type);

struct Patch { int type, block, face; int r[4]; int line; std::string name; };       // r: s1 e1 s2 e2, points from 1
struct Join { int block[2], face[2]; int r[2][4]; bool swap; int line; };

// One boundary face. The interior cells next to it are cell, cell+inward, ...; the ghosts cell-inward, cell-2*inward.
struct BFace { int cell, inward, face; int dir, side; int type, patch; };             // side 0 = min, 1 = max

struct Grid {
  std::vector<Block> blocks;
  std::vector<Patch> patches;
  std::vector<Join> joins;
  std::vector<std::string> wall_names;
  bool two_d = false;             // one cell in k everywhere, side faces Symmetry-Y
  int total = 0;                  // cells including ghosts
  long interior = 0;
  // Derived lists, valid for CPU and GPU.
  std::vector<int> ghost_dst, ghost_src;   // copy value[dst] = value[src]; both layers of all joins
  std::vector<BFace> bfaces;               // without the side faces of 2-D meshes
};

// Reads grid.x, grid.nmf and grid.json, runs every check, builds the lists. Throws with a clear message.
Grid read_grid(const std::string& dir);
// Same checks for a grid built in memory (tests).
void check_and_link(Grid& g);

struct Metrics {
  Arr<double> s[3][3];    // s[dir][xyz]: face area vector between cells i-1 and i, toward increasing index
  Arr<double> d[3][3];    // d[dir][xyz]: centre of cell i minus centre of cell i-1
  Arr<double> w[3];       // face value = w * q(i-1) + (1-w) * q(i), by distance to the face
  Arr<double> c[3];       // cell centres, with ghosts mirrored or copied across joins
  Arr<double> vol;        // cell volume; first ghost layer filled
  Arr<double> dist;       // distance to the nearest wall face (1e10 without walls), interior only
};
Metrics compute_metrics(const Grid& g);        // throws on non-positive volumes and collapsed faces
void compute_wall_distance(const Grid& g, Metrics& m);
