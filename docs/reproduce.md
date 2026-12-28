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

The [supplementary ONERA M6 case](m6_a606.md) compares run 565 at 6.06° on the standard meshes with two values of the SSTm stress limiter. It uses its own paired driver and separate output folders.

The [additional aircraft comparison](crm-study.md) uses NASA Test 197. Run `python3 tools/crm_compare.py --forces-only --out runs/crm-force` to check the lift-matched force differences directly from the public run table. The pressure diagnostics require the wing surfaces and grids from all nine calculations.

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
```

With the standard stage 4b results also present, `python3 solver/tools/display.py` builds the comparison and wing-root figures. These runs are expensive. The large grid took about 5.6 minutes to regenerate and check on the test system. Its uncompressed PLOT3D file is 354,882,028 bytes. Allow space for the intermediate wing-body grid, three field sets, surface data, logs and generated images.

The following digests identify the display grid used in the study. Machine and toolchain differences may affect floating-point reproducibility. The grid quality checks still apply.

```text
59ef6a3e2b593e485e70c8c2a58fdd9e92001a01f23253d19b5b4a0616fc0985  grid.x
69a5697d7690578990d040de716dcf4b32c317e12a2502ae21829ea701a7d72c  grid.nmf
```
