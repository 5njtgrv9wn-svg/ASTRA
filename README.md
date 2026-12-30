# ASTRA

ASTRA is an aerodynamics code for Apple Silicon. Build geometry from airfoil coordinates or IGES surfaces, generate point-matched structured meshes, then solve steady incompressible or compressible RANS with finite volumes on the CPU or Metal GPU. The same workflow covers a 2-D airfoil, a swept wing and a transport aircraft with a horizontal tail.

The optional [physical-time LES engine](les/README.md) resolves unsteady low-Mach flow on a uniform 3-D Cartesian lattice. Its CPU interface exchanges moving-wall positions, velocities and integrated reactions with a structural solver. Run `make les` to build it or `make check-les` for its short verification suite. The Python interface needs NumPy.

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

The [tail spacing study](docs/wall-spacing.md#tail-spacing-at-fixed-lift) varies a single input on the coarse mesh. Over the final 1,000 iterations, the three runs had [overlapping ranges for drag and separate ranges for pitching moment](docs/results/tail_study.svg).

The aircraft script retrieves the [NASA CRM IGES files](https://commonresearchmodel.larc.nasa.gov/geometry/iges-files/) if needed, verifies the source bytes, builds the wing-body and tail surfaces, and checks the generated grids. See the [reproduction instructions](docs/reproduce.md) for the regular refinement series and the larger display run.

A [clean checkout](docs/validation.md#independent-checks-of-the-display-run) reproduced the full 14.25-million-cell SSTm solution in 2,100 iterations. All six scientific output files matched the archive byte for byte. The solve took 2 h 23 min on an Apple M6. The peak process footprint was 9.03 GiB. The shared Metal buffers total 8.81 GiB. [Estimate memory for your own mesh](docs/memory.md) with `python3 tools/memory.py grids/crm_wbt/coarse`. Leave space for the operating system and concurrent applications.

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

The [ONERA M6 study at 6.06°](docs/m6_a606.md) compares 271 measured pressures on three meshes. Increasing the SSTm coefficient from 0.31 to 0.355 reduced pressure error by more than 60% on the two grids with converged pairs. One of the six runs reached its iteration limit with steady forces and unconverged residuals. A [separate continuation](docs/m6_a606.md#separate-continuation-of-the-stalled-fine-case) converged, with little change in the pressure error.

The single-phase steady solver's case files do not model engines, a vertical tail, structural deformation or conjugate heat transfer. The separate LES engine accepts imposed or externally coupled wall motion and has its own limits and tests. The steady aircraft validation does not transfer to unsteady LES.
