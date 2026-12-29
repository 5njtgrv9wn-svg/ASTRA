# Cell orientation and the horizontal tail cap

**All 30,511,480 hexahedra in the six checked wing–body–tail grids have positive Jacobian determinant throughout the cell.** One wall face on the display grid needs a different diagonal for drawing. The grid coordinates and flow solutions are unchanged.

## Interpreting a negative angle in the generation log

On the coarse grid the [tail generator](../mesh/src/gentail3d.cpp) prints a minimum angle of −13.6° during cap relaxation. In `relax_cap` it forms the cross product of successive edge directions at a corner, takes the signed component along the local CAD normal and applies the inverse sine. A negative value means the two normals point into opposite hemispheres. A sharp change in surface direction near the rim can produce this warning. The scalar omits the third, inward edge of a volume cell.

To check the final volume grid, take each trilinear cell on its own and test the determinant of its three local coordinate derivatives over the entire reference cube. To check what the renderer draws, project both possible triangle pairs onto the plane perpendicular to the wall area vector. These two tests use the final stored coordinates. The CAD normal enters neither test.

## Results by grid

The [block table](results/crm_hex.csv) gives the coordinate file hashes, cell counts, minimum bounds and locations. Divide each cell's lower bound by its own mean determinant before taking the minimum within a block. A positive ratio establishes local orientation. It cannot exclude intersections between distant cells, establish accurate CAD fit or bound flow error. Indices start at 1.

| Grid | Cells | Lowest bound / mean | Block | i, j, k | Wall faces | A–D split flagged |
|---|---:|---:|---:|---|---:|---:|
| Coarse | 2,462,784 | 0.121902 | 17 | 7, 44, 56 | 35,664 | 0 |
| Medium | 3,925,456 | 0.132839 | 17 | 14, 14, 69 | 50,836 | 0 |
| Fine | 4,943,448 | 0.141562 | 17 | 18, 14, 67 | 60,684 | 0 |
| Display | 14,254,224 | 0.096387 | 17 | 26, 11, 97 | 150,992 | 1 |
| Coarse −25% | 2,462,784 | 0.128234 | 3 | 5, 17, 13 | 35,664 | 0 |
| Coarse +10% | 2,462,784 | 0.128234 | 3 | 5, 17, 13 | 35,664 | 0 |

The last two grids use the [tail spacing variants](wall-spacing.md#tail-spacing-at-fixed-lift). The +25% trial failed the existing angle threshold and was excluded before solving. The coarse reference appears once.

## The one face that changes

Read the four vertices as A, B along the first row of a wall patch and C, D along the second. The perimeter order is A, B, D, C. For each consistently wound triangle with twice-area vector **t**, calculate its signed projected fraction

```text
n = (D − A) × (C − B)
fraction = (t · n) / (n · n).
```

For either split the two fractions sum to one. A zero or negative fraction flags that split. The [wall table](results/crm_warp.csv) covers 369,504 faces and identifies the largest angle between a corner normal and **n** within each region. The only flagged face was **147,809**, on the cap near the trailing edge. In the [viewer](reproduce.md#inspect-the-wall-mesh-and-solutions), enter `17 26 1 97 j-` and choose Geometry. This selects the wall cell at j = 1. The smallest normalized volume bound on this mesh occurs ten layers farther in, at j = 11.

The wall cell's bound divided by its mean is 0.209866. One corner normal lies 90.575° from **n**. The old A–D split gives projected fractions −0.001479 and 1.001479. With B–C they are 0.040313 and 0.959687. The [browser](../tools/walls.html) and the [image renderer](../solver/tools/render.cpp) switch to B–C when A–D fails and both B–C fractions are positive. Both found this same single face using the display coordinates. All seven published images reproduced byte for byte at their original scales.

The solver integrates one quadrilateral area vector per wall face. It uses half the diagonal cross product with the sign appropriate to the wall side. The flagged face accounts for 1.62 × 10⁻⁸ of the total wall area. With the SSTm solution at a₁ = 0.355, its Cₚ is 0.039868 and its [direct pressure drag](surface-loads.md) is −0.00000894 counts. This small contribution measures the local force at the saved state. It does not quantify the influence of the mesh on neighboring pressures or forces.

## How the bound works

The determinant of a trilinear mapping has degree at most two in each of the three reference coordinates. In the tensor Bernstein basis the weights are nonnegative and sum to one throughout the cube. The smallest coefficient bounds the determinant from below. Each weight integrates to 1/27, so the mean coefficient is the cell's integrated determinant. The mathematical basis and subdivision test are described in section 3 of [Johnen, Weill and Remacle, Robust and efficient validation of the linear hexahedral element](https://arxiv.org/abs/1706.01613).

[The checker](../tools/hex_jacobian.py) reads the binary64 coordinates as exact fractions with a common power-of-two denominator for each pair of planes. Each derivative is bilinear in the other two coordinates. Expand the scalar triple product of the four edge terms from each derivative. Accumulate the 64 terms by their three Bernstein indices. Multiplying each coefficient by eight clears the factors of two from the quadratic basis. This gives exact integer signs on the stored coordinates. Only the reported ratios need rounding.

A nonpositive corner value is a witness of failure. If another coefficient is nonpositive, subdivide at the midpoint in each direction and repeat. A cell still undecided at the depth limit is reported as unresolved and fails the check. Every cell in the table had strictly positive coefficients on the first pass. As a cross-check, a separate floating-point calculation evaluated 27 determinants per cell at all combinations of 0, ½ and 1, interpolated the coefficients and used tensor Simpson quadrature for the mean. All 823,809,960 samples were positive. The 108 minimum locations agreed and the normalized bounds agreed within 2 × 10⁻¹⁰.

## Repeat the checks

The tools use the Python standard library and need no flow output. Supply new output paths. To check the [display mesh](reproduce.md#display-aircraft) alone, run

```sh
mkdir -p runs
g=grids/crm_wbt_display/display
python3 tools/hex_jacobian.py --grid "$g" --workers 4 --out runs/display-hex.csv
python3 tools/crm_warp.py --grid "$g" --out runs/display-warp.csv
```

After generating the four reference grids and the [two accepted perturbations](wall-spacing.md#repeat-the-tail-spacing-comparison), run

```sh
python3 tools/hex_jacobian.py --archive . --trials runs/tail-spacing \
  --workers 4 --out runs/crm-hex.csv
python3 tools/crm_warp.py --archive . --trials runs/tail-spacing --out runs/crm-warp.csv
cmp runs/crm-hex.csv docs/results/crm_hex.csv
cmp runs/crm-warp.csv docs/results/crm_warp.csv
```

The volume tool accepts other three-dimensional ASTRA grids. The [wall tool](../tools/crm_warp.py) expects the checked CRM wing–body–tail patch names and orientations. It reports either flagged split and returns failure if both fail on any face or a reported extreme has an uncertified wall cell. Use the volume tool to test every cell. The [regression tests](../tools/test_hex.py) include a cell with positive corners and a negative interior determinant, a positive twisted cell requiring subdivision and a singular cell that reaches the depth limit.
