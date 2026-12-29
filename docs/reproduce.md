# Reproducing the calculations

Use a fresh checkout with the prerequisites in the [README](../README.md). Build with `make -j4`. Geometry scripts and the mesh generators resolve paths from the project root. Grids, fields and generated reports stay outside version control. A model test that depends on upstream CAD is skipped when its source is absent.

## Geometry

```sh
python3 tools/fetch_data.py all
python3 -m model.export naca0012 rae2822 onera_m6 crm_wb crm_wbt
python3 -m model.check_cases
sh model/tests/run.sh
```

The checked-in NACA, RAE and ONERA surface files support offline meshing. To rebuild the converted reference CSVs, use `python3 -m model.convert_reference` and `python3 -m model.convert_rae2822` after retrieving the original tables. Review any differences before comparing runs.

## Stages

For a single level, append `coarse`, `medium` or `fine` to the grid command. The stage solver expects all three. Running a stage writes new data at standard paths under `runs/`. Use a new checkout to preserve older results.

| Stage | Geometry | Prepare grids | Solver and report |
| --- | --- | --- | --- |
| 0 | Flat plate, manufactured solutions, precision | `tools/grids.sh 0` | `solver/run_stage 0` |
| 1 | NACA 0012 | `tools/grids.sh 1` | `solver/run_stage 1` |
| 2a | RAE 2822 | `tools/grids.sh 2a` | `solver/run_stage 2a` |
| 2b | RAE 2822 split into eight blocks, alternative three-block layout | `tools/grids.sh 2b` | Run 2a first, then `solver/run_stage 2b` |
| 3 | ONERA M6 | `tools/grids.sh 3` | `solver/run_stage 3` |
| 4a | CRM wing and body | `tools/grids.sh 4a` | `solver/run_stage 4a` |
| 4b | CRM wing, body and horizontal tail | Reuse grids from 4a | Run 4a first, then `solver/run_stage 4b` |

Use `python3 solver/tools/stage.py 2b` to regenerate a report from existing results without relaunching the solver. A successful report build can contain failed or missing checks. The original 816-cell plate and earlier long-nose-cell CRM mesh were additional comparisons. The current CRM generator builds the revised mesh. The fine tail calculation uses its own matched wing-body base called `fine_tail`.

To test additional measured NACA 0012 angles, run `python3 tools/polar.py --out runs/polar`. It runs 18 calculations at six incidences across three levels. The script reports each comparison, returns 1 if any miss the limits and preserves individual histories. Four drag comparisons missed the limits in the published run. For a shorter trial add `--levels coarse`. To render a complete SSTm result use `python3 tools/plot_polar.py runs/polar/polar.csv runs/polar/polar.svg`.

The [supplementary ONERA M6 case](m6_a606.md) compares run 565 at 6.06° on the standard meshes with two values of the SSTm stress limiter. It uses its own paired driver and separate output folders. The paired replot from the saved tables returns 3 because one original solution stalled. The [force and pressure history](m6_a606.md#recheck-force-windows-and-saved-fields) can also be plotted from the release tables.

The [additional aircraft comparison](crm-study.md) uses NASA Test 197. Run `python3 tools/crm_compare.py --forces-only --out runs/crm-force` to check the lift-matched force differences directly from the public run table. The pressure diagnostics require the wing surfaces and grids from all nine calculations.

The [tail spacing comparison](wall-spacing.md#repeat-the-tail-spacing-comparison) uses three coarse grids at the same target lift. The [CPU and Metal check](wall-spacing.md#compare-the-same-state-on-cpu-and-metal) reuses the default solution to compare one evaluation of the same flow state on each device.

## Display aircraft

```sh
tools/airplane.sh display
g=grids/crm_wbt_display/display
d=runs/crm_wbt_display/display
solver/bin/cfd --case cases/crm_wbt.json --grid "$g" --device gpu --flux roe \
  --out "$d/sst355_roe_albada" --sst-a1 0.355 --limiter van_albada
solver/bin/cfd --case cases/crm_wbt.json --grid "$g" --device gpu --flux roe \
  --out "$d/sa_roe_weno" --turbulence SA --limiter weno3
solver/bin/cfd --case cases/crm_wbt.json --grid "$g" --device gpu --flux roe \
  --out "$d/sa_qcr_roe_weno" --turbulence SA --qcr on --limiter weno3
make -C solver bin/render
solver/bin/render "$g" "$d/sst355_roe_albada" runs/pressure.png
solver/bin/render "$g" "$d/sst355_roe_albada" runs/sonic.png bubble=1
```

With the standard stage 4b results also present, `python3 solver/tools/display.py` builds the comparison and wing-root figures. These runs are expensive. The large grid took about 5.6 minutes to regenerate and check on the test system. Its uncompressed PLOT3D file is 354,882,028 bytes. Allow space for the intermediate wing-body grid, three field sets, surface data, logs and generated images.

The perspective renderer reads the reference speed, pressure and gas properties from `fields.json`. It averages adjacent cells to nodes within each block for display. The example mirrors the computed half about y = 0. Use `half=1` to see a single side. Set `eye=x,y,z` and `at=x,y,z` to view other geometries. Mach slices and `bubble=1` require a compressible run. The [wall viewer](#inspect-the-wall-mesh-and-solutions) gives the individual face values.

The following digests identify the display grid used in the study. Machine and toolchain differences may affect floating-point reproducibility. The grid quality checks still apply.

```text
59ef6a3e2b593e485e70c8c2a58fdd9e92001a01f23253d19b5b4a0616fc0985  grid.x
69a5697d7690578990d040de716dcf4b32c317e12a2502ae21829ea701a7d72c  grid.nmf
```

### Check the full SSTm calculation

The [input checksums](results/crm_display_inputs.sha256) cover the case, two regenerated surfaces, generation settings, join map and coordinates. The [output checksums](results/crm_display_sstm.sha256) cover the solution from the first solver command above. The other turbulence models are separate calculations. From the repository root, run

```sh
shasum -a 256 -c docs/results/crm_display_inputs.sha256
checks="$PWD/docs/results/crm_display_sstm.sha256"
(cd runs/crm_wbt_display/display/sst355_roe_albada && shasum -a 256 -c "$checks")
```

The [repeat calculation](validation.md#independent-checks-of-the-display-run) used the original case, a fresh start, the regenerated mesh, GPU single precision and a₁ = 0.355. The status file includes the commit and elapsed time, so it has no fixed checksum. Check its convergence reason, solver settings and force history even when the output bytes match. For a process memory measurement, prefix the solver command with `/usr/bin/time -l` on macOS.

## Inspect the wall mesh and solutions

For the aircraft pressure loads and area-weighted y⁺, see [the surface integration](surface-loads.md#reproduce). The published table reproduces the [drag changes](results/crm_drag.svg) without rerunning the simulations.

[The viewer](../tools/walls.py) creates a self-contained HTML file for a WebGL 2 browser. A checked grid with WALL patches is sufficient to inspect the geometry and wall blocks. Add one or more runs on that grid to see fields and differences. Pick a new output file each time. For the display example above, run

```sh
g=grids/crm_wbt_display/display
d=runs/crm_wbt_display/display
python3 tools/walls.py "$g" --mirror --out runs/mesh.html
python3 tools/walls.py "$g" "$d/sst355_roe_albada" "$d/sa_roe_weno" \
  "$d/sa_qcr_roe_weno" --mirror --out runs/aircraft.html
open runs/aircraft.html
```

- Orbit by dragging. Shift-drag pans and scrolling zooms about the pointer. On a touch screen pinch to zoom and pan. With the scene focused, use the arrow keys, +, − and Home. Choose a surface to fit the view to it. Zoom in to resolve individual grid lines.
- Select a face for the wall name, block and side, its one-based row number in the data, the sample location and all three fields. The [definitions](../solver/docs/OUTPUT.md#definitions) use free-stream dynamic pressure. The colors are constant over each face, with no interpolation between samples. The default scales stay fixed across solutions. Full range expands or contracts a scale to cover the selected field.
- Use **Find cell** with the one-based block, i, j and k from the [spacing report](wall-spacing.md). Spaces and commas both work. If two walls meet at a cell, add the face direction, for example `17 1 1 1 k-`. A lookup faces the wall from the fluid side and shows the grid lines. The viewer isolates the surface if another part obscures it. Select **All walls** and **Oblique** to return to the aircraft.
- To open the tail-tip example on the display mesh, append `#cell=17,109,1,96,j-&field=yplus` to the viewer URL. Other fields are `cp`, `cf`, `block` and `geometry`. Mesh-only viewers support the last two. The indices refer to the original half-model.
- Use `#cell=17,26,1,97,j-&field=geometry` to inspect the [warped face on the tail cap](mesh-orientation.md#the-one-face-that-changes). The sample panel marks the alternative display diagonal B–C.
- Use `--mirror` only for the positive-y half of a symmetric model. The extra half is a reflection. Face counts and coordinates always refer to the actual mesh. In a two-dimensional case the viewer shows the extruded one-cell strip.
- A comparison subtracts the chosen reference field at corresponding faces. Forces and the percentage of the selected area with negative streamwise shear refer to the active solution. Area is the magnitude of each face vector. Negative signed skin friction alone cannot identify a three-dimensional separation line. The display runs differ in incidence. The SSTm and SA setups also use different reconstruction limiters.
- The reader checks the block dimensions, wall names, face counts and projected sample coordinates in solver order against the map and PLOT3D data. Matching walls alone cannot certify identical volume coordinates, flow conditions or convergence. Stalled runs are labeled. Use the original CSV files for numerical analysis. The browser receives 32-bit coordinates and scalar data. Only the geometry and block views use shading.
