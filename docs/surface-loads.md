# Checking pressure drag from the surface solution

The aircraft calculation stores one line per wall face in `surface.csv` and integrated pressure and friction drag in `forces.json`. [The checker](../tools/wall_loads.py) reads the surface sample positions, pressure coefficients, signed shear magnitudes and y⁺. It rebuilds the force from the mesh and pressure samples before comparing the result with the integrated pressure drag. This is a consistency check on grid geometry, surface output and force normalization. Both estimates use the same simulated pressure.

## Protocol

Use the converged CRM calculations with wing, body and horizontal tail. Use the reference area S = 3.9092552169415784 in grid units squared from [the case](../cases/crm_wbt.json). The area corresponds to the simulated half. Do not reflect the grid or double the force.

1. Read the cell counts, patches and wall names in mesh order. Check the volume metadata, final status and incidence. The projected wall sample computed from the first cell must agree with the written coordinates to 6 × 10⁻⁹ times the larger of 1 and each coordinate's absolute value.
2. Split the four face nodes along the diagonal from (0,0) to (1,1) in local face coordinates. Sum the oriented area vectors of the two triangles. Orient the result **out of the fluid**, using the low or high side of the block. Check that it points from the first cell toward the wall. This triangle sum provides a second expression for the solver's cross product of face diagonals.
3. Accumulate the pressure force coefficient vector Σ Cp A / S, using the vector A above. For incidence α, the pressure drag is the dot product with (cos α, 0, sin α). Compare it with the pressure drag saved for each wall name and the total. Check the drag split into pressure and friction and the sum of the component forces.
4. Require absolute pressure-drag differences at most 10⁻⁷ in coefficient units, or 0.001 drag count. Require the saved pressure and viscous parts to sum to the written drag to 10⁻⁸, also the tolerance on summing wall values to the total. These are reporting tolerances for the CRM, set before processing the nine solutions. The surface file gives Cp to seven significant digits. The force calculation used the full field precision.
5. With `--check-volume`, check the first fluid cell of every wall face against `surface.csv`. Read `dp` from the [binary32 volume](../solver/docs/OUTPUT.md) with the stride and offset of each block. The solver stores pressure relative to the freestream and uses unit reference density. The comparison value is Cp = 2 dp / U², where U is the speed from `fields.json`. The command checks file size, layout, dimensions, block offsets and reference speed. It reads only the required samples through a read-only memory map.

The optional check reports two maxima. `cp_max_abs` is the absolute difference between surface and volume Cp. `cp_max_scaled` divides each difference by max(1, |Cp from volume|) before taking the maximum. Require the latter to be at most 6 × 10⁻⁷ to allow for rounding of both files. This pointwise check can catch pressure errors that cancel when integrated. Its scope is the adjacent row of cells at a no-slip wall. It does not inspect the rest of the volume.

Use the magnitude of each face's area vector to weight wall statistics. Report median, 95th percentile and maximum y⁺, the fractions of area with y⁺ above 1 and 2, and the area fraction where Cf is negative. Use the first sample at which the cumulative area reaches the indicated quantile. For a warped face the area-vector magnitude differs from the sum of the two unsigned triangle areas.

The [wall sampler](../solver/core/solver.cpp) uses a signed tangential traction magnitude for Cf. Its sign follows the projection along the freestream. The scalar does not provide the full viscous force vector. A negative sign can occur with local reversed flow. Use it as a diagnostic, especially over curved surfaces. The y⁺ column uses the solution's wall distance, local density, viscosity and wall shear. A mesh-only first-spacing warning and a solution-based y⁺ distribution answer different questions. Thresholds of 1 and 2 here describe the distribution. They are not pass criteria or estimates of drag error.

## Results

The [wall table](results/crm_wall_loads.csv) covers all nine archived fixed-lift runs, with five wall groups and one total per run. Integrating the 747,344 face samples gave **54 of 54** pressure drag values within tolerance. The largest absolute discrepancy was 3.04 × 10⁻¹⁰ or less. All component sums and drag splits passed. These checks use numerical output from the same solutions and add no tunnel data.

All 747,344 first-cell pressures agreed with the exported wall values. The maximum absolute Cp difference was 4.9833 × 10⁻⁷ or less, at the tip of the coarse wing. The largest scaled difference was 4.9578 × 10⁻⁷ or less, on the display wing with SA and QCR. Repeating the calculation with the volume check left the drag and wall-spacing results unchanged.

![Pressure and friction on four meshes and component changes in drag counts](results/crm_drag.svg)

The comparison uses SSTm at a₁ = 0.355 and the change is display minus fine. Both use the same reference dimensions. Wing and horizontal tail include their tips. A drag count is 10⁻⁴ in drag coefficient.

| Component | Pressure change | Friction change | Total change |
|---|---:|---:|---:|
| Fuselage | −9.43 | +0.39 | −9.04 |
| Wing | −4.58 | −0.21 | −4.79 |
| Tail | −3.98 | −0.03 | −4.01 |
| All | **−17.98** | **+0.15** | **−17.83** |

The fuselage accounts for the largest change in pressure drag. The pressure and friction numbers identify where the integrated surface traction changed. They cannot determine which local mesh changes caused the difference. The shock spacing, surface distribution and incidence all changed. Forces on one component depend on the rest of the flow.

### How much comes from projecting along a different direction?

The fine and display incidences were 2.276° and 2.288° respectively. Let P be the integrated pressure-force coefficient vector and e the unit vector along the freestream. Use subscripts 1 and 2 for fine and display. The [change table](results/crm_drag_changes.csv) splits the difference symmetrically by the identity

```
P₂ · e₂ − P₁ · e₁ = (P₂ − P₁) · (e₁ + e₂) / 2
                    + (P₁ + P₂) · (e₂ − e₁) / 2
```

The term from changing the pressure force is −19.04 counts. Changing projection direction contributes +1.06 counts. This second term is a geometric rotation. The first term still includes the physical response of the flow to the change in incidence. The calculation cannot replace a pair of fixed-incidence runs.

### Wall spacing in the computed flow

| SSTm grid | Area median y⁺ | Area 95th percentile | Maximum | Area with y⁺ > 1 |
|---|---:|---:|---:|---:|
| Coarse | 0.739 | 0.978 | 4.13 | 3.753% |
| Medium | 0.558 | 0.737 | 3.37 | 0.401% |
| Fine | 0.375 | 0.497 | 2.52 | 0.0009% |
| Display | 0.375 | 0.497 | 2.52 | 0.00085% |

On the display grid the highest sample is on the wing tip. Over the fuselage, the maximum is 0.607. The last two meshes have similar y⁺ distributions but different pressure drag. Keep the [geometric first-height warning](validation.md#independent-checks-of-the-display-run) with these statistics. The CSV fields `yplus_above_1`, `yplus_above_2` and `cf_negative` are fractions, whereas the last column here is a percentage. The reported area is the simulated wetted area in grid units squared.

## How much of the wing root shows reversal?

The [root table](results/crm_root.csv) compares three estimates of reversed flow in the upper wing-body corner. All use the same chordwise stations. The largest influence in the two SA runs is the change in the region on the wing. Its area from first-cell velocity decreases from 0.10980% to 0.02496% of squared root chord. The fuselage contribution decreases from 0.08258% to 0.05869%.

| Configuration | Original strip estimate | Face area from axial velocity | Face area from wall shear |
|---|---:|---:|---:|
| Fine SSTm, a₁ = 0.31 | 0.12317% | 0.13550% | 0.13461% |
| Fine SSTm, a₁ = 0.355 | 0.07524% | 0.08290% | 0.08290% |
| Display SSTm, a₁ = 0.355 | 0.08117% | 0.08692% | 0.08692% |
| Display SA | 0.18190% | 0.19239% | 0.19255% |
| Display SA with QCR | 0.07514% | 0.08365% | 0.08370% |

The entries give **wing plus fuselage area as a percentage of the squared root chord**. The CSV gives fractions. The original [display analysis](../solver/tools/separation.py) uses the distance across a strip of adjacent cells with negative axial velocity and integrates it along x. The [second calculation](../tools/crm_root.py) also sums the actual face-vector magnitudes inside the strip. This accounts for surface slope, width variation over a face and different treatment of the end stations.

The measurement uses the leading and trailing x extremes on the wing-body junction of block one. Retain the upper-side rows whose starting node has x/c between 0.5 and 0.998, excluding the blunt end. At each station start at the junction and stop at the first nonnegative sample independently on each wall. Disconnected negative samples farther out are excluded. Apply this rule first to the axial velocity in the adjacent volume cell and then to the signed skin friction from the solver. The latter uses tangential traction projected along the freestream for its sign. These two signs can differ, particularly on a curved surface at nonzero incidence.

The strip calculation reproduced the archived estimates on all nine runs. The area included by only one of the two sign tests, `both_disagree`, was at most 0.653% of the area selected by velocity. On the display mesh, switching on QCR in SA reduced the estimate by 58.69% for strips, 56.52% for face area from velocity and 56.53% for face area from shear. Both solutions held lift fixed, so incidence also changed. The result is a model sensitivity. No experimental area was available to score the prediction, and a sign test cannot resolve the topology of a three-dimensional separation line.

## Reproduce

To rerender the plot and component differences from the published table, run the first command below. To repeat the integration, supply the grid and run trees from stages 4b and display. The second command uses the paths in [the release run list](results/runs.csv) and verifies the archived forces, incidence and model. It targets reproduction of those particular results. Older run records omit the flux and QCR tags. The table preserves those omissions.

```sh
python3 tools/crm_loads.py --table docs/results/crm_wall_loads.csv --out runs/load-plot
python3 tools/crm_loads.py --archive . --check-volume --out runs/load-check
python3 tools/crm_root.py --archive . --out runs/load-check/crm_root.csv
```

The third command reads the velocity and signed skin friction on the two wall patches in block one. To check a new converged 3D solution without requiring the archived values, supply its actual case and grid. This example uses [the aircraft display calculation](reproduce.md).

```sh
python3 tools/wall_loads.py --check-volume --case cases/crm_wbt.json \
  --grid grids/crm_wbt_display/display --out runs/display-loads.csv \
  runs/crm_wbt_display/display/sst355_roe_albada
```

Supply additional run folders on the same grid to compare them. Omit `--check-volume` if the original `fields.bin` files are unavailable. This skips the two Cp columns and the individual pressure checks. The generic command checks output consistency. Match the case, incidence convention and grid to the calculation. Surface location checks cannot establish that two meshes coincide throughout their interiors.
