# ASTRA

ASTRA is a finite-volume aerodynamics code for Apple Silicon. Build geometry from airfoil coordinates or IGES surfaces, generate point-matched structured meshes, then solve steady incompressible or compressible RANS on the CPU or Metal GPU. The same workflow covers a 2-D airfoil, a swept wing and a transport aircraft with a horizontal tail.

![Surface pressure coefficient on the NASA Common Research Model at Mach 0.85](docs/results/display_front.svg)

*NASA Common Research Model, Mach 0.85 and a target lift coefficient of 0.500. Surface pressure comes from the computed half-model, mirrored for display. The 18-block grid contains 14,254,224 cells.*

## Run an airfoil

Use macOS on Apple Silicon with Apple Command Line Tools, Make and Python 3.9 or later. The standard build uses C++20, Objective-C++, the system Metal framework and the Python standard library. The executable compiles its embedded GPU kernels at runtime. Run commands from the repository root.

```sh
make -j4
make sample
cat runs/sample/forces.json
```

The sample builds a 36,864-cell NACA 0012 C-grid, checks its quality, and solves at Mach 0.15, Reynolds number 6 million and 10° incidence. It selects the compressible equations explicitly for comparison with published CFD. To run the incompressible equations in double precision on the CPU, use the same grid and a separate output folder.

```sh
solver/bin/cfd --case cases/naca0012_a10.json --grid grids/naca0012/coarse \
  --out runs/naca-cpu --device cpu --precision double
```

Inspect `status.json` for convergence and `history.csv` for residuals and forces. The [input and output guide](solver/docs/OUTPUT.md) explains the coefficient conventions, restart files and exit codes. Keep separate output folders for runs you want to retain.

## Run the aircraft

```sh
tools/airplane.sh coarse
solver/bin/cfd --case cases/crm_wbt.json --grid grids/crm_wbt/coarse \
  --out runs/aircraft --device gpu --sst-a1 0.355 --flux roe --limiter van_albada
python3 tools/walls.py grids/crm_wbt/coarse runs/aircraft --mirror --out runs/aircraft.html
open runs/aircraft.html
```

The [offline surface viewer](docs/reproduce.md#inspect-the-wall-mesh-and-solutions) colors each wall face by pressure, signed skin friction, wall distance or block. Select a face to inspect the sample. Omit the run folder to view a mesh before solving.

The [surface load check](docs/surface-loads.md) integrates pressure on the mesh and compares the result with the solver's pressure drag for each component. On the display grid, SSTm at a₁ = 0.355 produced 17.83 fewer drag counts than on the fine grid. The largest contribution came from a decrease in fuselage pressure drag. [See the breakdown by mesh and component](docs/results/crm_drag.svg).

The aircraft script retrieves the [NASA CRM IGES files](https://commonresearchmodel.larc.nasa.gov/geometry/iges-files/) if needed, verifies the source bytes, builds the wing-body and tail surfaces, and checks the generated grids. See [reproduction instructions](docs/reproduce.md) for the regular refinement series and the larger display run. The earlier display calculation took about 2.3 hours for SST. [Estimate memory for your own mesh](docs/memory.md) with `python3 tools/memory.py grids/crm_wbt/coarse`. The display grid alone requires 8.81 GiB of shared Metal buffers. Allow for other host arrays, the operating system and concurrent applications.

## Numerical methods

| Component | Implementation |
| --- | --- |
| [Geometry](model/) | Analytic NACA section, interpolating splines, IGES reader, trimmed NURBS surfaces, B-spline export to C++ |
| [Mesh](mesh/) | C-grids, joined blocks, wing tips, wing-body junctions and tail blocks, boundary-layer spacing and shock clustering |
| [Mean flow](solver/docs/DESIGN.md) | Cell-centred finite volumes, artificial compressibility below Mach 0.3, compressible RANS otherwise, with per-case override |
| [Flux and reconstruction](solver/physics/) | Roe, HLLC and AUSM+-up for compressible flow, MUSCL limiters and WENO3 |
| Turbulence | SSTm, SST-Vm and Spalart–Allmaras, optional QCR with SA |
| Execution | Multithreaded CPU in single or double precision, Metal GPU in single precision, host mesh metrics in double precision |

## What has been checked

`make check` runs offline model, grid, CPU, GPU, shock-tube and reporting tests. CAD checks require the corresponding upstream files. `make check-full` retrieves the [pinned inputs](data/downloads/README.md) and adds the manufactured-solution study. The optional NumPy path is skipped when NumPy is absent.

See the [validation record](docs/validation.md), [check table](docs/results/checks.csv) and [run table](docs/results/runs.csv) for measured errors and the limits of the comparisons. The aircraft with tail met the planned convergence and reporting checks. Its drag still depends on mesh resolution. The [NASA tunnel and workshop comparison](docs/crm-study.md) examines the support, loaded wing shape and fixed-lift differences. Several earlier airfoil and wing comparisons and four high-incidence drag points in the [additional polar](docs/results/ladson-polar.svg) missed their targets. The [numerical plan](PLAN.md) preserves the original criteria and design history.

ASTRA covers single-phase steady flow. Its case files do not model engines, a vertical tail, structural deformation or conjugate heat transfer.
