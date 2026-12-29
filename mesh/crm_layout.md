# CRM block layout

Half model, wing and body of the NASA Common Research Model, from `model/shapes/crm_wb.bsp`. Lengths are in reference chords (275.80 in).
Tags as in PLAN.md: [L] and similar = page opened, listed at the end; everything else is our design, calculation or measurement on the meshes.

**Status.** `bin/genwb3d crm_wb <level> grids` builds the real wing-body. Gate: passed on coarse, medium and fine without exceptions; `solver/tools/checkgrid.py` accepts all three. The present settings gather cells at the nose and tail; those grids are in `grids/crm_wb_v2`. The first version, with long cells there, is in `grids/crm_wb`; the program no longer builds it. The older analytic stand-in, case `wb_standin`, still builds with the same program and passes the gate on all three levels. **The stand-in is not the CRM.** The [wing–body–tail layout](#version-with-tail-as-built) has also been built and checked on four grids.

## Idea

The half fuselage surface is a sheet whose whole edge lies on the symmetry plane. The wing root section is a hole in that sheet.
So the sheet can be covered by **one O-mesh**: i goes around the wing section, j runs from the wing out to the symmetry line over the crown, nose, keel and tail. Pushing this sheet outward along k gives the whole volume.

- k leaves the fuselage at right angles and then follows the wing span; j leaves the wing at right angles.
- The symmetry plane is the j-max face everywhere. The far field is the k-max face, a half sphere.
- The nose and tail need no collapsed line: the j-max line simply passes over them.
- Past the wing tip the hole is filled by a ring and an inner block that sit on NASA's round tip cap.

The fifth workshop's common meshes used only five blocks [L, M] and are described as point-matched O-O [E]. We did not see a drawing of those blocks, so this layout is our own, not a copy. One warning from the workshop is used here: a block face with both symmetry and join conditions caused trouble for some participants [L]. Below, every face has one type of condition, except where a join has to be cut into ranges.

## Blocks

Cells i × j × k. i goes around the wing section, j away from the wing, k away from the body. In blocks 3 and 4, j is the span direction.

| Block | Coarse | Medium | Fine | Contents |
|---|---|---|---|---|
| 1 inboard shell | 120 × 80 × 96 | 160 × 88 × 100 | 240 × 96 × 102 | body to wing tip |
| 2 outboard shell | 120 × 80 × 80 | 160 × 88 × 88 | 240 × 96 × 90 | wing tip to far field |
| 3 tip ring | 120 × 80 × 14 | 160 × 88 × 16 | 240 × 90 × 18 | closed ring on the cap, k inward |
| 4 tip inner | 50 × 80 × 10 | 68 × 88 × 12 | 102 × 90 × 18 | H block inside the ring |
| **Sum** | **1,864,000** | **2,944,128** | **4,977,720** | limit 5,000,000 |

Fine dimensions divide by 6. The three levels are built one by one from the table `kLevels` in `genwb3d.cpp`; none is a thinned copy of another.

| Layers away from a wall | Coarse | Medium | Fine |
|---|---|---|---|
| wing side (j of blocks 1 and 2) | 80 | 88 | 96 |
| body to wing tip (k of block 1) | 96 | 100 | 102 |
| cap to far field (k of block 2, j of 3 and 4) | 80 | 88 | 90 |

The first row holds the agreed counts. Lines from body to tip have fine cells at both ends, so they need about 100 on every level. On fine, the last row is 90 instead of 96 because of the cell limit.

| Block | imin / imax | jmin | jmax | kmin | kmax |
|---|---|---|---|---|---|
| 1 | joined to each other | WALL `wing` | Symmetry-Y | WALL `fuselage` | block 2 kmin |
| 2 | joined to each other | block 3 kmin | Symmetry-Y | block 1 kmax | FARFIELD |
| 3 | joined to each other | WALL `wing_tip` | FARFIELD | block 2 jmin | block 4 (four ranges) |
| 4 | block 3 kmax | WALL `wing_tip` | FARFIELD | block 3 kmax | block 3 kmax |

## Spacing reached

| Place | Target | Coarse | Medium | Fine |
|---|---|---|---|---|
| First cell, target | | 1.06e-5 | 7.95e-6 | 5.3e-6 |
| First cell, smallest (tip cap at the trailing edge) and largest | target | 5.6e-6, 1.33e-5 | 4.3e-6, 9.95e-6 | 2.8e-6, 6.6e-6 |
| Leading edge, inner wing | 0.1% local chord [L] | 0.22% | 0.16% | 0.10% |
| Shock band, upper side, x/c 0.42 to 0.62 | 0.3-0.5% chord | 1.07-1.54% | 0.80-1.20% | 0.54-0.83% |
| Same band near the tip | 0.3-0.5% chord | 1.6% | 1.2% | 0.9% |
| Largest cell along the chord | | 4.3% | 3.2% | 2.2% |
| Largest spanwise step | | 0.44 | 0.34 | 0.44 (10% of semispan) |
| Nose, longest cell on the symmetry line within 0.1 of the point | about 0.02 [L] | 0.068 (0.23) | 0.049 (0.13) | 0.032 (0.11) |
| Tail, longest cell on the symmetry line aft of x = 9.0 | about 0.02 [L] | 0.109 (0.38) | 0.082 (0.26) | 0.058 (0.23) |
| Largest jump in length between neighbours on the symmetry line | | 1.4 (10.6) | 1.3 (13.0) | 1.3 (19.8) |
| Nose within 0.1 of the point, longest cell edge in any direction | about 0.02 [L] | 0.093 (0.093) | 0.065 (0.073) | 0.041 (0.107) |
| Tail aft of x = 9.2, longest cell edge in any direction | about 0.02 [L] | 0.162 (0.30) | 0.096 (0.21) | 0.066 (0.20) |
| Longest cell edge anywhere on the body | | 0.41 (0.52) | 0.31 (0.52) | 0.22 (0.39) |
| Trailing-edge base | at least 12 cells [L] | 6 | 8 | 12 |
| Far field | about 100 chords | 113 from the origin | 113 | 113 |

Values in brackets: the first version. The wing has the same nodes along the chord in both. The cells came from the middle of the body, where the lines used to be crowded, so the cell counts did not change.

The workshop's guideline first cell for a medium mesh was 0.000985 in, or 3.6e-6, for y+ about 2/3 [L]. Our 5.3e-6 on fine is for y+ about 1.

## Distance from NASA's surface

Largest distance of the wall nodes, from `shape.hpp` projections:

| Wall | Coarse | Medium | Fine | Where |
|---|---|---|---|---|
| wing | 4.5e-8 | 2.2e-8 | 3.9e-8 | |
| wing_tip | 2.8e-7 | 2.6e-7 | 2.9e-7 | cap at the trailing edge |
| fuselage | 1.06e-4 | 1.10e-4 | 1.10e-4 | next to the lower wing root, 0.02 to 0.03 ahead of the trailing edge |

Next to the wing-body line the body mesh runs on a local plane through that line and joins NASA's surface 0.002 away from it, at the trailing edge 0.012. This is on purpose: NASA's fairing rounds off and folds there. Beyond 1e-5 it concerns 673 of 23,377 body nodes on fine, beyond 1e-4 only 6.

Between the nodes the flat cell faces cut corners by much more: on fine up to 7e-3 on the body (2e-2 in the first version, at the tail) and 7e-3 on the wing (face centres).

## How it is generated

1. Take a smooth reference body close to the fuselage: half ellipse, cylinder, half ellipse, on a bent axis. Its offsets at distance d are the k surfaces ("shells"), from the body to the far field. The shell through the wing tip is the tip plane.
2. Put nodes on the wing at fixed fractions of arc length. The first station is v = 0 of the wing surface, which is the wing-body line; it is not a plane y = const.
3. On each shell, flatten the half surface to a disc with a conformal map. The symmetry line becomes the circle and the wing section is a hole. Draw the j lines as field lines of a charged wing whose charges are solved so that each line ends at its chosen node on the circle.
4. Do this on 34 key shells only and spline the points in d.
5. Move the points to the real wing and fuselage; these shifts fade out away from the wall.
6. Even out the body surface by sliding its nodes along it (`slide3d.hpp`), then gather them at the ends:
   - On the symmetry line the nodes are placed directly by a length law: a set length at the nose point and at the tail edge, growing by 0.1 per unit of distance. The rest of the lines follow the older rule.
   - Along the j lines the same kind of law limits the lengths near both ends, and the rest of each line stretches to make up for it. The nodes first move along their lines to these places, because sliding alone does not carry them far. This is repeated 3 or 4 times, followed by a pass that repairs angles.
   - The shells outside follow by taking over the body's fractions of line length, fading with exp(-d²). Only the small remainder is carried outward as a displacement.
   - At the tail the sides meet the symmetry plane at only 17 degrees. The lines leaving the tail edge therefore tilt 28 to 48 degrees up or down within that plane, and straighten within about 0.1.
7. Build the tip (`wbtip3d.hpp`), see below, and repair the last bad cells there (`mend3d.hpp`).
8. Move nodes along their lines where needed to keep the growth at or below 1.184 in the first third of the layers. Copy joined faces, write, run `bin/check`.

### Tip cap

- The block corner lies on the smooth rim, with about 60 degrees for each of the three cells around it. The sheet between the shells and the ring flares outward and levels off within about one tip thickness; behind the blunt trailing edge three times later, because the end face of the cap leans aft there.
- The first cell along that sheet grows with the distance from the cap, so thin cells are not twisted.
- Behind the trailing edge the cap ends in an upright blade 0.0019 wide and 0.006 high. Marching the layers off it folds cells. The repair moves every third layer or so by minimising an energy that is infinite for folded cells (Garanzha and others, 2021, [memory]), splines the result to the layers between, and finishes with a pass over all layers.

### Lessons

- **Never solve neighbouring thin shells separately.** They are 5e-6 apart, so tiny differences fold the cells. Splining between keys cured this, for the shells and again at the tip.
- **Do not trust the body's normal on the wing-body line near the trailing edge.** NASA's fairing patch folds over itself there. The normal is taken a little to the side.
- **Use the same limits for a wing node and its neighbours.** Different clamps on the angle between wing and body folded the whole corner on the stand-in, and did not show on the CRM.
- **Two checkers are better than one.** `bin/check` accepts a cell if one of its four splits into tetrahedra is positive. `checkgrid.py` asks for two particular ones. The repair now makes all four positive.
- **In a parallel sweep, two nodes that share any term must not move together.** A growth term reaching two nodes along a line made builds differ slightly from run to run. They are now bit-identical.
- **Carry large shifts outward as fractions of length, not as vectors.** Vectors pushed points across the symmetry plane under the aft belly and folded cells there.
- **Let the landing points change slowly with distance.** End lengths growing by 0.3 per unit of distance from the body slanted the k lines to 2.6 degrees; 0.1 leaves more than 12.
- **Test stacks of shells, not single ones.** Angles between shells do not show on one shell. Shells 42 to 66 together stay below 1 M cells.
- **Check every level.** The fairing fold damaged only the fine mesh.
- The command-line words `root` and `tip` build block 1 or blocks 2 to 4 alone, below 1 M cells on coarse; shell numbers test single shells.

## Weak spots

| Place | What | Coarse / medium / fine |
|---|---|---|
| Nose and tail | still 1.5 to 3 times the guideline of 0.02 on fine | see above |
| Tail edge | first cell lower than the target, because the lines leave at a slant | 3.5e-6 instead of 5.3e-6 on fine |
| Tip cap at the trailing edge | smallest angles away from walls; growth above 1.2 inside the boundary layer beyond the first third of the layers, which the gate does not test | 10.5 / 10.4 / 10.4 degrees; growth 1.35 / 1.56 / 1.69 |
| Joins around the cap | cell height jumps across the join of blocks 2 and 3 at the trailing edge | 7.9 / 9.2 / 17.3 |
| Trailing edge of the wing | length jump from the last chordwise cell to the base cells | 7.7 / 7.4 / 7.1 |
| Outside the boundary layer | growth away from the wing, and body to tip | largest 2.9 / 2.8 / 2.6 |
| Shock band | 0.54% at best on fine, against 0.3 to 0.5% wanted | see above |
| Wake | an O-mesh does not follow the wake with fine cells | |

Smallest angles near walls: 22.7 / 20.3 / 20.1 degrees against a limit of 20, so medium and fine pass with little to spare. The [run table](../docs/results/runs.csv) records the subsequent wing–body calculations.

If the wake or the tail proves to matter: split block 1 aft of the trailing edge into its own block for the tail and the wake, or add a C-type block behind the trailing edge, about 0.4 M cells taken from blocks 1 and 2.

## Version with tail (as built)

`bin/gentail3d crm_wbt <level> <grids root> <folder of a wing-body grid>` (mesh/src/gentail3d.cpp) reads a finished grid of `genwb3d` and changes it only in a patch behind the wing. All other nodes are copied, so there the two grids are the same bit for bit. Coarse and medium start from grids/crm_wb_v2; fine starts from `genwb3d crm_wb fine_tail`, a wing-body grid with fewer cells (below).

**Geometry.** Wing and body in crm_wbt.bsp are identical to those in crm_wb.bsp. The tail's root line runs over one body patch from (8.121, 0.258, 0.927) to (8.879, 0.123, 0.937), root chord 0.758, and lies on the body to 1e-12. Its trailing edge ends 0.41 ahead of the body's tail edge. The trailing edge is blunt (0.0019), the tip is at y = 1.523 with a chord of 0.322, and the cap is round with a triangle behind it, as on the wing. Tail and body normal are 12 to 30 degrees from a right angle.

**Why not the earlier sketch.** A rectangle cut out of the shells gives the tail only as many columns as the rectangle has cells round it, so the whole wing-body mesh had to be gathered there. Instead, extra cell layers are added that begin and end on the symmetry plane and never reach the wing.

| Part (blocks) | Cells | Role |
|---|---|---|
| kept grid (1 to 6) | as in the wing-body grid | blocks 1 and 2 are cut at j; 5 and 6 are the rest, from the patch round the nose |
| patch | 2A x B of the shell, all k | taken out of the kept grid; centred on the tail edge |
| core (15, 16) | 2A x B x all k | the same cells, pushed aft to the tail edge |
| wrap (7 to 14) | 2(A + B) x M x all k | M new layers between kept grid and core, from the top to the bottom centre line |
| finger (17, 18) | 2(p + q) x L x K1 and p x q x L | fills a box of p x q cells of the wrap up to shell K1: L layers round the tail. The rows run up the tail and over the rim of the cap; the last block sits on the cap |

| Level | A | B | p | q | M | L | K1 | columns round the tail |
|---|---|---|---|---|---|---|---|---|
| coarse | 12 | 10 | 16 | 28 | 37 | 52 | 70 | 88 |
| medium | 16 | 14 | 20 | 36 | 47 | 56 | 74 | 112 |
| fine | 24 | 16 | 24 | 36 | 48 | 54 | 72 | 120 |

**Method.**

1. Places in the patch are (a, b): cells of the kept grid counted from the tail edge and from the symmetry plane. The tail stays at nearly the same (a, b) on all shells above the boundary layer, so two plans, one for the body and one for the shells round the tail tip, serve for all shells and are blended in between. Each plan includes a ring round the tail section and is found by minimising the distortion of its cells on several shells at once (`relax`).
2. Shells between the nodes of the kept grid are cubic in (a, b), one-sided at the ends of the tail edge. The nodes on the body are projected onto it; that shift fades over 0.3 chord.
3. Rows of the finger follow the shells up to 0.02 from the body and are then spread over the span. On the body and in its layer the lines from tail to box come from the plan, farther out they are Hermite curves.
4. `Mender` fits the whole finger, then the poor cells. `level_out` moves nodes along the lines from the walls where the growth is above 1.18.
5. Joins are found by comparing the points of all outer cell faces, so they are bit-identical or the program stops.

**Result.** All levels pass `mesh/bin/check` without exceptions and `solver/tools/checkgrid.py`; repeated builds are identical.

| Level | Cells | Smallest angle near walls / elsewhere | Largest growth near walls |
|---|---|---|---|
| coarse | 2,462,784 | 22.7 / 10.46 | 1.195 |
| medium | 3,925,456 | 20.3 / 10.40 | 1.195 |
| fine | 4,943,448 | 20.6 / 10.35 | 1.195 |

Nodes on the walls are at most 1.1e-4 from the shape (beside the wing's trailing-edge root corner, as in the wing-body grids); new body nodes at most 1.2e-6, tail 6e-15, tail cap 1e-8.

**Fine starts from a smaller wing-body grid.** `genwb3d crm_wb fine_tail` has 192 cells round the wing instead of 240 and 90 layers instead of 96 off the wing: 3,755,160 cells, gate passed. The v2 fine grid leaves no room for the tail below 5 million. The drag with and without tail on fine must therefore be compared with `fine_tail`, not with v2 fine. Coarse and medium compare with v2 directly.

**Weak spots.** Fine has only 1.26 times the cells of medium, so the three levels are no even refinement. The largest spanwise cell on the tail is 0.16 chord (coarse, medium) and 0.20 (fine), 10 to 15 % of its span. Growth over whole lines, which the gate does not limit, reaches 10 to 20 at the blunt trailing edge of the tail cap. Near the nose of the tail cap neighbouring spanwise cells differ by up to a factor of 4 to 5. Block sizes are not divisible by 6, so few coarser levels can be made by leaving out nodes. The [validation record](../docs/validation.md) reports the subsequent fixed-lift solutions.

**Lessons.** (1) The box needs a front well ahead of the tail: the patch must reach forward to about x = 7.3. (2) The nodes on the box must be free in the plan; with fixed ones, lines met the box at 6 degrees near its corners. (3) Rows in the body's layer must take their places from the row on the body; found one by one, they differ by more than the first cell. (4) On the 0.0019 wide base all columns need the same spacing along the span, else its cells shear. (5) Where the kept grid's front corner of the patch is sharp (44 degrees for A = 24, B = 18 on fine), the two new cells there share that angle and fail; choose A and B where it is above 60. (6) The checker counts 160 degrees as 20: own quality tools must do the same.

## Display level

The display grid has 18 blocks with 14,254,224 cells, or 16,452,384 with two ghost layers. The [full rebuild](../docs/validation.md#independent-checks-of-the-display-run) reproduced the mesh and the converged SSTm solution byte for byte. The [wall spacing study](../docs/wall-spacing.md) locates the largest jumps near the tail. The sizes stand in `kDisplay` (genwb3d.cpp) and in the row `display` of the tail table (gentail3d.cpp). Block sizes are not divisible by 6.

- **Shock.** `WingShock` holds the shock's place on the upper surface along the span. Planned cells there are 0.31 to 0.32 % of the local chord out to 0.81 of the span, 0.36 % at 0.90, 0.45 % at 0.935 and 0.55 % at the tip. Growth outside is at most 1.14.
- **Tail edge of the body.** With 164 spanwise cells the checker's near-wall zone reaches layer 55, 0.16 chord from the body. There the lines leaving the lower end of the tail edge came down to 10 degrees. The wide fan these lines need at the wall now fades within 0.04 chord to 0.7 of its tilt (`FANFAR`, `FANLEN`), and `BEND` is 0.145. That gives 20 degrees or more.
- **Root of the tail.** The ring mesh on the body is evened before the layers are built (`relax_root`), and its first layer uses the wall direction of the second one, because NASA's surface is uneven within a first cell there.
- **Plans.** Three plans between body and tail tip, and one far out, keep the lines apart where one blend of two plans folded them.
- **Rows past the tail tip.** They are evened step by step away from the tail (`tailrows3d.hpp`), which brings the largest jump there from 21.7 to below 9.
- **Last touch.** `touch3d.hpp` moves the few nodes around cells just under the angle limit, inside one block only. On the first full build it lifted 9 cells, at the wing tip's trailing edge and in the wing's corner with the body, from 17.6 degrees or more to above 20.
- **Trials.** Parts below 1 million cells: `gentail3d ... PART=2` (lowest layers round the tail's root) and `genwb3d ... <shell numbers>`. `PART=1` builds the tail blocks alone. Judge spanwise parts with the near-wall zone of the full mesh: a part with 128 cells passes where the full 164 would fail.

## Sources opened

- [L] Levy and others, [Summary of Data from the Fifth AIAA CFD Drag Prediction Workshop](https://ntrs.nasa.gov/api/citations/20130003313/downloads/20130003313.pdf): five blocks, meshing guidelines, the face-condition warning.
- [M] Morrison, [Statistical Analysis of CFD Solutions from the Fifth Workshop](https://ntrs.nasa.gov/api/citations/20130003238/downloads/20130003238.pdf): five blocks, cell counts.
- [E] [NASA report 20140000502](https://ntrs.nasa.gov/api/citations/20140000502/downloads/20140000502.pdf): "point-matched O-O topology".

These were read from NASA's text versions through an automatic page reader, without the figures. Not opened: Vassberg's paper on the common meshes (AIAA 2011-3508), which should hold the block drawing.
