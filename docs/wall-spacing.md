# Wall spacing around the fuselage and horizontal tail

The [surface viewer](reproduce.md#inspect-the-wall-mesh-and-solutions) shows curved grid lines near the body and the horizontal tail. A line can follow a curved surface while the next layer stays nearly normal to the wall. To separate those effects, examine the angle of each line along the wall, then look through the first layer of the mesh at the same locations. The following diagnostics use the four CRM wing–body–tail grids and the converged SSTm solution with a₁ = 0.355 on each grid.

## Quantities to measure

Use the wall quadrilaterals recorded in the neutral map. Each wall face provides one sample. At intersections a single volume cell can touch two different wall faces. Count both, since the wall normals and height targets apply independently. In addition to the whole aircraft and its five named wall groups, include these overlapping subsets.

- The aft fuselage patch in block 17, which meets the horizontal tail.
- The first 5% of local chord on the horizontal tail, excluding the tip cap. At each span station on the structured grid, find the minimum and maximum x along the chord. Normalize each node by these extrema before averaging the four fractions at a wall face. Include the face if the mean is at most 0.05. This includes both sides of the leading edge.

Compute the largest change of tangent at the four corners of each wall face in either surface index direction. Use the angle between two successive grid edges in the same increasing direction. Zero denotes a straight line. Only use triples of nodes in the same patch. A change of tangent over a single edge is resolution dependent. It can also be large at a rounded leading edge.

Use the diagonal cross product of the wall quadrilateral to define the area vector. The vector from the wall-face centre to the centre of its opposite face in the first layer sets a second direction. Resolve this displacement into a normal height and an angle away from the inward wall normal. Compare the height with the generator target. Report the fraction of wall area outside the mesh checker's ±10% height band, and the fraction with y⁺ above one, using the same face areas. Statistics labelled p95 use the nearest rank over faces counted equally. Verify all wall coordinates against the projected sample locations in the solution file and compare each patch's mean and extreme heights with the mesh report.

For the same first-layer cells, calculate the six outward area vectors independently of the solver. Use half the cross product of the diagonals, as in [the flow code](../solver/core/mesh.cpp). The closure error is the norm of their sum divided by the sum of their norms. A uniform vector dotted with a closed set of faces gives zero net flux. Compute the error first in double precision, then after rounding each component of each area vector to binary32. Accumulate both sums in double precision. This isolates storage roundoff. It does not include arithmetic during the flow update or the wall boundary condition.

## What the grids show

Of 150,992 wall faces on the display mesh, 1,546 fall outside the height band. These occupy 0.263% of the wall area. On the fuselage the area fraction is 0.0483%. The height warning is real, though a count of faces gives extra weight to the smallest cells. The worst departure from the normal is 75.45° on the fuselage in block 15, cell (25, 17, 1), where the checker also finds the minimum first height. The sharpest fuselage turn, 130.20°, touches a different cell in block 9 at (17, 1, 1).

The four grids provide 298,176 wall samples. The [complete table](results/crm_spacing.csv) identifies each maximum by block, i, j, k in one-based indexing. Ties use the first face in map traversal order. The following rows describe the display mesh. Angle columns report the 95th percentile over faces. The height target is 5.3 × 10⁻⁶ reference chords.

| Wall or subset | Faces | Tangent change | Departure from normal | Area outside height band | Largest y⁺ |
|---|---:|---:|---:|---:|---:|
| Fuselage | 54,104 | 10.96° | 34.73° | 0.0483% | 0.607 |
| Fuselage at tail | 11,160 | 11.57° | 26.35° | 0.00076% | 0.508 |
| Horizontal tail without cap | 17,280 | 11.73° | 21.55° | 0.1327% | 1.058 |
| First 5% of tail chord | 2,245 | 13.44° | 25.80° | 0.2066% | 1.058 |
| Tail cap | 3,384 | 32.89° | 1.88° | 0.4436% | 0.924 |

The cap shows why wall curvature and layer direction need separate checks. A pronounced turn on its surface can occur beside a layer that leaves the wall almost normally. Over all four meshes the worst relative area closure error was 9.80 × 10⁻¹⁴ in double precision and 5.81 × 10⁻⁸ after storing the vectors in single precision. The display mesh alone gave 3.82 × 10⁻¹⁴ and 5.72 × 10⁻⁸.

For the signed angle reported by the cap generator, see the [cell orientation check](mesh-orientation.md). It also identifies one warped wall face at the trailing edge of the display mesh and checks the full interior of the neighboring cells.

### A local spacing jump at the tip

Only five display-grid faces on the horizontal tail exceed y⁺ = 1. All five are near the tip at the leading edge. They cover 0.00163% of the leading-edge subset. The maximum, 1.0577, is on block 17 at (109, 1, 96). The next grid point in k is where the full-length growth ratio reaches **8.9023**. To inspect it, select wall distance in the [viewer](reproduce.md#inspect-the-wall-mesh-and-solutions) and enter `17 109 1 96 j-` under **Find cell**. This selects face 140,792 in the original wall file. The two consecutive edges along the surface are about 0.000665 and 0.005920 reference chords long.

This peak and the [reported growth of 1.195](validation.md#independent-checks-of-the-display-run) describe different portions of the grid. In block 17 the k lines start on the fuselage and run outward along the tail. The first third from the fuselage is subject to the wall growth limit. At k = 97 the line crosses from the tail onto its cap. The tail's wall-normal direction is j. At this location the large change is tangential to that wall. See [the block layout](../mesh/crm_layout.md#display-level) and the `largest_growth_ratio_all_layers` entry in `grid.json`.

The closure check, low local y⁺ and steady forces are consistent with a resolved first layer over most of these surfaces. They cannot bound the aerodynamic error introduced by the tip spacing. The [change in tail drag of −4.01 counts](results/crm_drag_changes.csv) from fine to display includes changes throughout the aircraft grid as well as a change of incidence.

## Repeat the check

After the [display run](reproduce.md#display-aircraft), specify the checked grid and its matching SSTm solution. The program reads the coordinates from PLOT3D, uses the map for wall traversal and matches the projected sample points in `surface.csv`.

```sh
python3 tools/crm_spacing.py --grid grids/crm_wbt_display/display \
  --run runs/crm_wbt_display/display/sst355_roe_albada --out runs/display-spacing.csv
```

For all four grids, put the original grid and run directories below the same root in the [recorded layout](results/runs.csv). In that root the command is

```sh
python3 tools/crm_spacing.py --archive . --out runs/crm-spacing.csv
```

An independent calculation with triangulated face areas, directions from differences of unit vectors and separate reads of the four PLOT3D and wall files reproduced all 32 regions' face counts, area fractions, angle percentiles, height statistics and y⁺ extrema. The supplied program uses only the Python standard library.

## Tail spacing at fixed lift

Changing the spacing near the cap tests whether the solution responds to the distribution of points along the tail. Use the 2,462,784-cell coarse grid to keep the aircraft, CAD surfaces, cell count, connections and wall height target fixed. Change only `RIM0`, the end spacing input to the spanwise distribution in [gentail3d.cpp](../mesh/src/gentail3d.cpp). This redistributes a band of points between the body and the cap. It also changes some of the volume grid around them. The coarse and display grids have different spanwise distributions.

The planned trials decreased and increased `RIM0` by 25% from 0.005. If a mesh failed its checks, the fallback was a 10% change on the same side. The 25% increase produced two angles of 8.222° at block 17, (5, 45, 54) and (6, 45, 54), below the 10° minimum. That grid was excluded before any flow calculation. All three accepted meshes passed without exceptions. The minimum angles were 22.67° near walls and 10.46° elsewhere. Growth near walls stayed below 1.195. The first-height warning remained on each mesh. All 106,777 checked vertices on the 60 block joins matched.

| Grid | RIM0 | Last spanwise edge at the nose | Largest ratio at front of rim | Largest ratio over all layers | Moved volume nodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 0.00500 | 0.006082 | 1.510 | 16.45 | 0 |
| −25% | 0.00375 | 0.004599 | 1.997 | 12.44 | 331,229 |
| +10% | 0.00550 | 0.006672 | 1.377 | 18.05 | 331,127 |

The two measures of spacing change in opposite directions. The maximum across all layers occurs at the **trailing** edge on all three coarse grids, at (1, 1, 66) in block 17. A larger end spacing reduces the jump near the leading edge while increasing it at the trailing edge. The display grid has its largest jump near the leading edge.

In both variants, 2,225 of 5,874 nodes on the main tail surface moved. The 15,977 fuselage nodes and all 15,140 wing, wing-tip and tail-cap nodes stayed fixed. Some interior points moved in blocks 7, 9, 11, 12, 13, 17 and 18. The [mesh table](results/tail_mesh.csv) gives the counts, largest displacements and coordinate file hashes.

### Test conditions

Start each solution from freestream at Mach 0.85 with the same SSTm model at a₁ = 0.355, Roe flux, van Albada limiter and single precision on Metal. Adjust incidence for a target lift of 0.500 ± 0.001, allowing up to 6,000 iterations. Require normal residual convergence and a peak-to-peak range over the final 1,000 iterations below 0.001 in lift and 0.00005 in drag. Report a drag change inside the observed force range as unresolved. These ranges measure convergence within one calculation. They cannot establish a discretization error or confidence interval.

To measure pressure changes at the same locations, compare the first-layer cells on each variant with those of the default mesh. Keep a face only when all eight vertex coordinates of its cell agree exactly between the two grids. Exclude cells even if just the interior vertices moved. Read pressure directly from the single-precision volume files and divide the pressure perturbation by the freestream dynamic pressure. For the difference in pressure coefficient, report the area-weighted mean and RMS over the retained faces, the maximum absolute difference and the first cell attaining that maximum. The [matched pressure table](results/tail_pressure.csv) gives the fraction of baseline wall area retained by region. The aft-body subset also contributes to the full fuselage row.

### How the loads are combined

Combine the wing with its tip, and the horizontal tail with its cap. The [component table](results/tail_balance.csv) lists the lift, drag and pitching moment from the final force report, along with the pressure and friction parts of drag. For moment, integrate the pressure contribution directly from the binary pressure field. At a wall, use the area vector **S** pointing out of the fluid and the position **r** of the first-cell centre projected onto the face plane. The contribution to the pitching moment coefficient is

```text
Cp × [(rz − z₀) Sx − (rx − x₀) Sz] / (reference area × reference chord).
```

Use the moment centre and normalization from [the CRM case](../cases/crm_wbt.json). Sum over each component. The remainder is the reported total moment minus this pressure term. It includes both the effect of shear and any integration roundoff. The scalar signed skin friction alone cannot reproduce the full shear vector. A separate calculation used the rounded wall pressures and sample positions in `surface.csv` and area vectors from two triangles per face.

The final 1,000 records also give minimum, maximum and mean values for moment and drag. The moment ranges are a diagnostic added after observing the −25% trial. Only the original convergence conditions determined when each run stopped.

### Flow results

**The total drag changes are smaller than the variation during convergence. The pitching moment responds to both changes in spacing.** Each fresh run converged after 1,900 iterations. The final 1,000-record ranges overlap for drag and stay separate for moment. Comparison of the window means gives the same ordering as the final records. The [solution table](results/tail_flow.csv) gives the means, ranges, final values and history hashes.

![Plan view of the upper tail grid, with the ranges of drag and pitching moment at fixed lift](results/tail_study.svg)

*Left, lines from block 17 for i = 12–53 on the default mesh, projected onto the x–y plane. The colors compare the same row on the three meshes. Right, all values use the final default solution as the origin. One drag count equals 0.0001 in drag coefficient.*

| Grid | Lift | Incidence | Drag | Drag range in counts | Pitching moment | Moment range |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Default | 0.499855 | 2.251206° | 0.03209651 | 0.202 | −0.050442 | −0.050517 to −0.050433 |
| −25% | 0.499859 | 2.251601° | 0.03209750 | 0.194 | −0.050238 | −0.050310 to −0.050225 |
| +10% | 0.499855 | 2.251015° | 0.03209274 | 0.199 | −0.050555 | −0.050633 to −0.050548 |

Reducing the input spacing lowered tail drag by 0.0738 counts. The fuselage added 0.0525 and the wing added 0.0312. The net increase of 0.0099 counts included 0.0085 from pressure and 0.0015 from friction. Increasing the input spacing by 10% reduced total drag by 0.0377 counts, including 0.0346 from pressure and 0.0031 from friction.

The tail contributes most of the change in pitching moment. At −25%, the tail's contribution rose by 0.000189, compared with an overall increase of 0.000204. At +10%, its contribution fell by 0.000119, compared with a total decrease of 0.000113. In both cases the pressure change accounts for more than 99% of the change in overall moment. For the three grids, the independent wall integration reproduced the twelve pressure moments within 3.1 × 10⁻⁹. Over the 106,992 wall faces the largest discrepancy between pressure coefficients from wall and volume outputs was below 5 × 10⁻⁷.

| Same-cell comparison | Area retained | RMS change in Cp at −25% | RMS change in Cp at +10% |
| --- | ---: | ---: | ---: |
| All walls | 90.66–90.67% | 0.0000558 | 0.0000335 |
| Fuselage | 97.82% | 0.0000472 | 0.0000338 |
| Fuselage in block 17 | 30.14% | 0.000259 | 0.0000941 |
| Wing without tip | 100% | 0.0000647 | 0.0000326 |
| Tail without cap | 1.78–1.87% | 0.000238 | 0.0000823 |
| Tail cap | 55.25% | 0.000276 | 0.0000882 |

The small retained area on the main tail surface makes the integrated loads more informative there. The largest change among the matched cells in each trial was on the cap, 0.000949 at −25% and 0.000350 at +10%. Peak y⁺ over the front 5% of the horizontal tail was 1.699 on the baseline, 1.732 at −25% and 1.691 at +10%. Peak fuselage y⁺ stayed within 0.0001 of 1.1846. The count of faces with negative signed skin friction on the tail including the cap was 645, 645 and 646 in that order. These counts alone cannot establish the area of a separation region.

These changes include a small adjustment of incidence by the lift controller and the redistribution of interior nodes. They establish sensitivity of the coarse-grid moment under those conditions. They do not measure the effect of changing just the curvature of a fuselage line, identify an optimal spacing or quantify the error on the separate display grid.

### An output difference isolated to eddy viscosity

The fresh default run reproduced the archived coarse grid, history, loads, wall samples, sensor and volume metadata byte for byte. In the volume data all 17,239,488 entries in the seven restart arrays matched. The eighth array, derived eddy viscosity, differed in 17,305 cells. The largest absolute change was 4.37 × 10⁻¹¹ in solver units, and the largest relative change was 3.99 × 10⁻⁷.

An earlier output path recomputed the final gradients and eddy viscosity on the host. The current Metal path uses the device evaluation. Holding the seven input arrays fixed, evaluating them once on the CPU reproduced the entire older volume file exactly. Evaluating them on Metal reproduced the fresh volume file exactly. The maximum difference was five steps between adjacent single-precision values. The reported load coefficients, surface samples and sensors were identical. This checks one saved state and makes no claim about following identical iteration paths on different devices. The [display replay](validation.md#independent-checks-of-the-display-run) used the newer output path in both runs.

### Repeat the tail-spacing comparison

Start in a fresh checkout. The [aircraft script](../tools/airplane.sh) creates the coarse wing–body parent and a standard tail grid. Build each variant from that same parent. The first argument after the parent path changes only `RIM0`, a spacing parameter in [the tail generator](../mesh/src/gentail3d.cpp). Check each map against the original, then apply the mesh checker, the independent grid reader and the solver's own grid check before starting a fresh solve. Use separate folders. The three jobs run in sequence. All use the original nominal wall height of 0.0000106.

```sh
set -e
make -j4
tools/airplane.sh coarse
out=runs/tail-spacing
mkdir -p runs
mkdir "$out"
for name in base low high10; do
    case "$name" in
        base) size=0.005 ;;
        low)  size=0.00375 ;;
        high10) size=0.0055 ;;
    esac
    work="$out/$name"
    mkdir "$work"
    mesh/bin/gentail3d crm_wbt coarse "$work" grids/crm_wb_v2/coarse "RIM0=$size"
    grid="$work/crm_wbt/coarse"
    cmp grids/crm_wbt/coarse/grid.nmf "$grid/grid.nmf"
    if test "$name" = base; then cmp grids/crm_wbt/coarse/grid.x "$grid/grid.x"; fi
    mesh/bin/check "$grid"
    python3 solver/tools/checkgrid.py "$grid"
    solver/bin/cfd --check-grid "$grid"
    solver/bin/cfd --case cases/crm_wbt.json --grid "$grid" --out "$work/flow" \
      --device gpu --precision single --sst-a1 0.355 --flux roe \
      --limiter van_albada --max-iter 6000
done
python3 tools/crm_tail.py "$out" --variants low high10 --out runs/tail-review
python3 tools/crm_tail_plot.py "$out" runs/tail-review --out runs/tail-review/tail_study.svg
```

[The analysis](../tools/crm_tail.py) reads `RIM0` from the documented folder names. The grid file stores the coordinates. The measured edge lengths can differ from the prescribed parameter. The report counts each block's copy of a shared point and compares the three coordinates with the same indices in the baseline. The nose is the minimum x along the shared row at k = 66 on block 17, j = 1. Take the larger length ratio in either direction across this row. The front maximum includes all row nodes with normalized chord position up to 0.05. This restriction is different from the whole-grid search for the largest growth across all layers.

For the solutions the script checks the force windows, residuals, pressure at each wall face and pressure drag. The columns ending in `_counts_vs_base` give the change from the default calculation multiplied by 10,000. The horizontal-tail value includes the cap, which is also listed separately. Counts of negatives use signed skin friction on wall faces.

To inspect the rejected trial separately, run these commands after generating the wing–body parent above. The last command is expected to exit with a failed angle check. Inspect `runs/tail-spacing/high/crm_wbt/coarse/grid.json` for the two affected cells and stop there.

```sh
mkdir runs/tail-spacing/high
mesh/bin/gentail3d crm_wbt coarse runs/tail-spacing/high grids/crm_wb_v2/coarse RIM0=0.00625
mesh/bin/check runs/tail-spacing/high/crm_wbt/coarse
```

To redraw just the [comparison figure](results/tail_study.svg) without solving again, generate the three accepted grids with the same commands above, omitting the flow runs and the two final Python commands. The [plot program](../tools/crm_tail_plot.py) checks the coordinate file hashes against the published tables.

```sh
python3 tools/crm_tail_plot.py runs/tail-spacing docs/results --out runs/tail-study.svg
```

### Compare the same state on CPU and Metal

A diagnostic restart isolates the eddy viscosity evaluation from further iteration. The solver reads the first seven arrays and evaluates gradients and eddy viscosity before the first update. The single-record limit stops it there. The `stalled` status and exit code 3 are expected for this diagnostic. Use the same mesh, case and model as the baseline, with a separate output directory for each device.

```sh
set -e
base=runs/tail-spacing/base
dest=runs/frozen
mkdir "$dest"
for device in cpu gpu; do
    rc=0
    solver/bin/cfd --case cases/crm_wbt.json --grid "$base/crm_wbt/coarse" \
      --out "$dest/$device" --restart "$base/flow" --max-iter 1 \
      --device "$device" --precision single --sst-a1 0.355 \
      --flux roe --limiter van_albada || rc=$?
    test "$rc" = 3
done
python3 tools/restart_fields.py "$base/flow" "$dest" --out "$dest/tail_restart.csv"
```

[The comparison](../tools/restart_fields.py) requires exact agreement of the seven input arrays in each output. For the derived viscosity, the relative difference divides the absolute difference by the larger magnitude. For nonnegative finite values, subtracting the two binary32 bit patterns as unsigned integers counts the representable steps between them. See the [array layout](../solver/docs/OUTPUT.md#fieldsbin-fieldsjson) and the [measured differences](results/tail_restart.csv).
