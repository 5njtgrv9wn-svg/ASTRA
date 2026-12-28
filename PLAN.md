# ASTRA numerical design and validation criteria

This is the original design record from December 2026, edited for public use. Some design ideas were exploratory. For the implemented options and actual results see [the overview](README.md), [solver I/O](solver/docs/OUTPUT.md) and [validation record](docs/validation.md).

Evidence tags: **[measured]** = run on this Mac. **[Sn]** = source opened, listed in section 12. **[memory]** = known from general CFD knowledge, not checked against a source; check before relying on it. **[estimate]** = our calculation.

## 1. Goal and fixed requirements

Finite-volume RANS solver with the k-omega SST model, running on macOS on this Mac Mini, going from a 2-D NACA airfoil in low-speed air to a multi-block 3-D transport airplane in transonic flight.

- Incompressible equations below Mach 0.3, compressible equations at Mach 0.3 and above.
- We build the geometry and the meshes. Structured meshes, refined in boundary layers, at shocks and where the flow changes quickly.
- Every 3-D mesh stays below 5 million. We read this as total cells over all blocks, and use a working ceiling of **4.8 million**.
- Parameters and validation data come from papers and NASA.
- Flux splitting and precision are our choice; single precision is enough for data.
- People define the model and check figures. Everything between is automatic.
## 2. The computer, and what it allows

| Item | Value [measured] |
|---|---|
| Chip | Apple M6: 2 super + 4 performance + 6 efficiency CPU cores, 12 GPU cores |
| Memory | 16 GB shared by CPU and GPU; Metal's recommended working set is 12.7 GB, largest single buffer 9.5 GB |
| Free disk | 120 GB |
| System | macOS 27.2.1, Metal 4 |
| Compiler | Apple clang 21 (Command Line Tools), C++23 works, GNU Make 3.81 |
| Missing | Xcode, offline `metal` compiler, Homebrew, CMake, Fortran, OpenMP, numpy, scipy, matplotlib |
| Python | 3.9.6 |

| Test | Result [measured] |
|---|---|
| Metal kernel compiled from source at run time | works, so Xcode is not needed |
| Metal kernel using `double` | rejected by the compiler |
| Memory bandwidth, GPU alone | 136-139 GB/s |
| Memory bandwidth, CPU alone | 123-129 GB/s |
| Memory bandwidth, both together | 132-133 GB/s in total |

Consequences:

1. **CPU and GPU share one memory limit.** Running both on the same field loop gives no more total bandwidth than one alone. Cutting the mesh into a "CPU part" and a "GPU part" will therefore not speed up memory-bound loops on this chip. Section 7 divides the work by kind instead. This was a simple array test, not a CFD kernel, so the solver team must repeat it with the real one.
2. The GPU works in single precision only. Double precision work must run on the CPU.
3. Build with `make` and `clang++`. Embed Metal source and compile it at run time. Use Grand Central Dispatch for CPU threads, since OpenMP is absent.
## 3. Stages and cases

| Stage | Case | Equations | Mesh | Main reference |
|---|---|---|---|---|
| 0 | Verification: uniform flow, manufactured solution, NASA flat plate | both | single block | [S1] |
| 1 | NACA 0012, low speed | incompressible | single-block C | [S2] |
| 2a | RAE 2822, transonic | compressible | single-block C | [S4] |
| 2b | Same case | compressible | multi-block | stage 2a result |
| 3 | ONERA M6 wing, transonic | compressible | multi-block, up to 4.0 M cells | [S5] |
| 4a | NASA Common Research Model (CRM), wing + body | compressible | multi-block, up to 4.8 M cells | [S6] |
| 4b | CRM with horizontal tail | compressible | multi-block, up to 4.8 M cells | comparison with 4a; test data to be located |

The CRM is a public NASA design representing a wide-body transport, with cruise Mach 0.85 and design CL 0.5 [S7]. It is the closest thing to a Boeing airplane that has open geometry and test data. Real Boeing geometry is not public.

At zero sideslip the airplane is symmetric, so we mesh **half** of it with a symmetry plane. The half model uses the whole 4.8 M budget, which doubles the resolution at no cost in accuracy for this case.

### 3.1 Conditions

**Stage 0, flat plate** [S1]: Mach 0.2, Re 5 million per unit length, plate 2 units long, T = 540 R. NASA gives Cf at x = 0.97 from 0.002691 (CFL3D) on the finest mesh (208,896 cells) to 0.002665 on 13,056 cells. Those values use the SST-V variant; NASA describes the V and Vm results as essentially the same here. This Mach 0.2 case is run with the compressible solver on purpose, as a code check.

**Stage 1, NACA 0012** [S2]: Re 6 million, angles 0, 10 and 15 degrees, fully turbulent. NASA's sharp-trailing-edge shape:

`y = ±0.594689181 [0.298222773 √x − 0.127125232 x − 0.357907906 x² + 0.291984971 x³ − 0.105174606 x⁴]`

| Angle | NASA CFL3D, SST: CL | CD | Experiment (Ladson, tripped, 80 grit) |
|---|---|---|---|
| 0 | 0.0000 | 0.00809 | CD 0.00809 at −0.05° |
| 10 | 1.0778 | 0.01236 | CL 1.0707, CD 0.01201 at 10.12° |
| 15 | 1.5068 | 0.02219 | CL 1.5129, CD 0.01900 at 15.26° |

NASA's numbers are from a **compressible** code at Mach 0.15 with a point-vortex far-field correction. By the Prandtl-Glauert rule an exactly incompressible lift is about 1.1% lower, so expect CL near 1.066 at 10 degrees [estimate]. We also run our compressible solver at Mach 0.15 for a like-for-like comparison.

**Stage 2, RAE 2822** [S4]: Mach 0.729, angle 2.31°, Re 6.5 million, T = 460 R. NASA hosts the coordinates and a measured pressure file labelled with exactly these conditions.
- Integrating that file gives CL = 0.743 [estimate from S4 data]. Its steepest pressure drop on the upper surface is between x/c 0.525 and 0.575.
- NASA's own WIND run of this case gives CL 0.731 and CD 0.0121 (from the posted lift and drag forces).
- From memory, 0.743 is the measured lift of **Case 6** (tested at Mach 0.725, 2.92°), and 0.729 / 2.31° are its wall-corrected conditions. NASA's overview page also names Case 6. Do not mix it with the often-used **Case 9** (CL 0.803, CD 0.0168 [S10, seen as search extract only]). Case 9 is an optional extra.

**Stage 3, ONERA M6** [S5]: Mach 0.84, angle 3.06°, Re 14.6 million on root chord (11.7 million on mean chord), T = 540 R, sharp trailing edge. Lengths scaled so root chord = 1: reference area 1.15315, mean chord 0.80167, semispan 1.47602, moment centre at the origin. Pressures were measured at span stations 0.20, 0.44, 0.65, 0.80, 0.90, 0.96 and 0.99. NASA notes the sixth is 0.96, not the 0.95 printed in older references.

| Reference (Spalart-Allmaras model, not SST) | Cells | CL | CD |
|---|---|---|---|
| CFL3D | 1.08 M | 0.2660 | 0.01735 |
| CFL3D | 8.65 M | 0.2664 | 0.01692 |
| CFL3D | 69.2 M | 0.2693 | 0.01696 |

**Stage 4a, CRM wing-body** [S6]: Mach 0.85, Re 5 million on the reference chord, T = 100 °F, **CL fixed at 0.500 ± 0.001** by adjusting the angle. Full-airplane reference area 594,720 in² (use 297,360 for the half model), chord 275.80 in, aspect ratio 9.0, moment centre x = 1325.90 in, z = 177.95 in.

Median of 37 workshop solutions (fifth Drag Prediction Workshop); 1 count = 0.0001 in CD:

| Mesh | Cells | Angle | CD, counts | CM | Spread of CD (1 std. dev.) |
|---|---|---|---|---|---|
| Tiny | 0.64 M | 2.293 | 267 | −0.1080 | 9.8 |
| Coarse | 2.16 M | 2.234 | 256 | −0.1117 | 4.6 |
| Medium | 5.11 M | 2.220 | 253 | −0.1128 | 3.2 |
| SuperFine | 138 M | 2.178 | 250 | −0.1157 | 2.1 |

### 3.2 What the 5 million limit costs

Those workshop meshes are structured half-model meshes, so the table applies directly. At 4.8 M cells the typical answer is about 253 counts against 250 on the finest mesh. **The cell limit itself costs roughly 3 counts, or about 1%** [estimate]. That is good enough for lift, drag, pressure and shock position. It is not enough to resolve small design changes of 1-2 counts, buffet, or fine detail at the wing-body corner and wing tip.

With a tail (4b) the same cells cover more surface, so wing accuracy falls. Engines, pylons and a vertical tail are left out of the base plan for the same reason.

## 4. Equations and numerical methods

### 4.1 Equations

- **Compressible (Mach ≥ 0.3):** Favre-averaged Navier-Stokes for density, momentum and total energy; ideal gas, γ = 1.4, Pr = 0.72, Pr_t = 0.90. Sutherland viscosity with μ₀ = 1.716e-5 kg/(m s), T₀ = 491.6 R, S = 198.6 R [S3].
- **Incompressible (Mach < 0.3):** constant density and viscosity, no energy equation, solved by artificial compressibility: a pseudo-time pressure term `(1/β) ∂p/∂τ + ∇·u = 0` is added, which vanishes at steady state. Rogers and Kwak at NASA pair this with upwind flux-difference splitting [S9, abstract only]. It keeps the same finite-volume structure, mesh code and implicit sweeps as the compressible solver. Start with β between 1 and 10 times U∞² [memory].

The solver picks the equations from the case Mach number. `force_equations` overrides this for verification runs only.

### 4.2 Turbulence: Menter SST, the NASA "SSTm" form [S1]

```
D(ρk)/Dt = P − β* ρ ω k + ∇·[(μ + σk μt) ∇k]
D(ρω)/Dt = (γ/νt) P − β ρ ω² + ∇·[(μ + σω μt) ∇ω] + 2(1−F1)(ρ σω2/ω) ∇k·∇ω
P    = μt S²;   in the k equation use min(P, 20 β* ρ ω k)
μt   = ρ a1 k / max(a1 ω, Ω F2)
F1   = tanh(arg1⁴),  arg1 = min[ max(√k/(β* ω d), 500ν/(d² ω)), 4ρ σω2 k/(CDkω d²) ]
F2   = tanh(arg2²),  arg2 = max(2√k/(β* ω d), 500ν/(d² ω))
CDkω = max(2ρ σω2 (1/ω) ∇k·∇ω, 1e-20)
φ    = F1 φ1 + (1−F1) φ2 for σk, σω, β, γ;   γi = βi/β* − σωi κ²/√β*
```

Constants: σk1 0.85, σk2 1.0, σω1 0.5, σω2 0.856, β1 0.075, β2 0.0828, β* 0.09, κ 0.41, a1 0.31.

- The "m" form leaves the (2/3)ρk term out of the momentum and energy equations.
- `1e-20` is dimensional and close to the bottom of the single-precision range. Scale it to our units and test that it has no effect.
- Wall: k = 0 and ω = 60 ν / (β1 Δd₁²), with Δd₁ the distance to the first point off the wall. Resolve to the wall; no wall functions.
- Far field: k/a∞² = 9e-9 and μt/μ = 0.009, as NASA's runs used.
- SST-V (vorticity production) is a switch, needed for the flat-plate comparison.

### 4.3 Discretization

| Item | Choice | Reason |
|---|---|---|
| Layout | cell-centred finite volume, 2 ghost layers | forces and block joins are simple |
| Compressible flux | Roe flux-difference splitting with an entropy fix; HLLC as a switch | NASA's reference codes used Roe on the flat plate [S1] |
| Incompressible flux | Roe-type splitting of the artificial-compressibility system | same code structure [S9] |
| Reconstruction | MUSCL on primitive variables, κ = 1/3, van Albada limiter in transonic cases | second order; smooth limiter helps convergence |
| Turbulence advection | first-order upwind | same as NASA's flat-plate runs [S1]; second order as a switch |
| Viscous terms | full Navier-Stokes, face gradients corrected along the cell-to-cell line | needed at the wing-body corner |
| Pseudo-time | local time step, implicit; CFL ramps up automatically | steady flow |
| Implicit solve, first version | point-block Jacobi | simplest correct GPU version |
| Implicit solve, final version | red-black line sweeps normal to the wall, 3-level multigrid (FAS) | see below |
| Turbulence coupling | k and ω solved separately from the mean flow; destruction terms implicit; both kept positive | robust |
| Far field | characteristic conditions; point-vortex correction in 2-D | matches NASA [S2] |

Bombardier's structured multi-block RANS code found the same thing we expect: on the M6 wing with 3 multigrid levels, GPU time fell from 234 s with point Jacobi to 169 s with red-black line sweeps, and weaker smoothers with more sweeps suit GPUs better than CPUs [S8].

### 4.4 Precision

- Mesh coordinates are stored in **double**. In single precision a point near x = 1 is resolved to about 1.2e-7, too coarse for a first cell of 3e-6.
- Face areas, volumes and wall distance are computed in double on the CPU, then stored in single.
- Fields are single precision. Pressure is stored as the difference from free stream, and the free-stream flux is subtracted, to limit cancellation.
- Forces are summed in double on the CPU.
- The CPU solver is a template that also runs fully in double. This is how we show that single precision is good enough (section 9).

## 5. Interfaces between teams (binding)

### 5.1 Folders

```
ASTRA/
  PLAN.md
  model/    model team only
  mesh/     mesh team only
  solver/   solver team only (includes plotting and stage reports)
  cases/    <case>.json          written by the model team
  data/     reference data       written by the model team
  grids/    <geometry>/<level>/  written by the mesh team (not in git)
  runs/     <case>/<level>/<id>/ written by the solver team (not in git)
  figures/  stage<N>/            model/, mesh/, flow/ subfolders, one per team
```

**Names:** a case is named after its geometry, optionally followed by `_aNN` (angle) and `_comp` (forced compressible). Cases that share a geometry share its grids: `naca0012_a10` uses `grids/naca0012/`. `model.check_cases.geometry_of(case)` gives the mapping.

### 5.2 Axes and units

- x downstream, y toward the right wing tip, z up. Right-handed.
- 2-D cases lie in the x-z plane and are **one cell thick in y**, from y = 0 to y = 1. Section 3's airfoil "y" becomes z.
- NACA and RAE: chord = 1, leading edge at the origin. M6: root chord = 1. CRM: inches in the source file, divided by 275.80 so the reference chord = 1. Moment centres and areas in the case file use mesh units.
- Angle of attack rotates the free stream, never the mesh.
- All blocks are right-handed (positive volume).

### 5.3 Model to mesh

`model/` provides a Python package. All values in double.

```
from model.api import load
g = load("naca0012")            # also rae2822, onera_m6, crm_wb, crm_wbt
g.curves[name].point(t)         # t in [0,1] -> (n,3)
g.surfaces[name].point(u, v)    # (n,3)
g.surfaces[name].normal(u, v)   # unit, pointing into the air
g.surfaces[name].project(xyz)   # nearest u, v, point, distance
g.edges                         # leading/trailing edge, tip, wing-body line, symmetry line
```

**For C++ code:** `python3 -m model.export <name>` writes the same shape as B-splines to `model/shapes/<name>.bsp` (format described in `model/export.py`), and the header `model/shape.hpp` reads and evaluates it with the same calls. Its `project` also takes a starting (u, v). `on[edge][surface]` gives an edge's (u, v) on each adjoining surface; take shared points from the edge itself so that both sides are identical.

2-D sections: the parameter runs from the lower trailing edge (0) round the leading edge to the upper trailing edge (1), and v is y. Edges are `leading_edge`, `trailing_edge_lower` and `trailing_edge_upper`; the last two coincide exactly when the edge is sharp. `flat_plate` has a case and a grid but no model geometry: the plate is x = 0 to 2 at z = 0, with wall name `plate`.

Surface names: `airfoil`, `wing`, `wing_tip`; on the CRM also `wing_te` and `wing_tip_te` (the thick trailing edge), `tail`, `tail_te`, `tail_tip`, `tail_tip_te`, and the body as NASA's own 11 patches `fuselage_*`, collected in `groups["fuselage"]` (C++: `project(p)` gives patch, u, v, point and distance over all patches). On the CRM the wing and tail start at the body: v = 0 is the edge `wing_body` or `tail_body`. `body_top` and `body_bottom` are the symmetry lines, y exactly 0. The CRM `.bsp` files are 32 MB and not in git; run the export to make them.

Largest allowed gap at a shared edge: 1e-7 in mesh units. Exception, present in NASA's own CRM file: the body misses the wing's thick trailing-edge corners by up to 9.3e-5, so take the wing-body points from the edge.

### 5.4 Mesh to solver

Each `grids/<geometry>/<level>/` holds three files. Levels are `coarse`, `medium` and `fine`.

**`grid.x`**: multi-block PLOT3D, little-endian binary, **no Fortran record markers**. int32 number of blocks; int32 ni, nj, nk (points) for each block; then for each block all x, all y, all z as float64, with i running fastest.

**`grid.nmf`**: NASA neutral map file, plain text [S11]. Faces: 1 kmin, 2 kmax (i, j); 3 imin, 4 imax (j, k); 5 jmin, 6 jmax (k, i). Primary and secondary directions are in brackets, and index ranges are points, starting at 1. A `ONE_TO_ONE` line gives both blocks, faces and ranges, and Swap is TRUE when the primary directions of the two faces are not aligned. Reversed directions are written as decreasing ranges.

| Type | Meaning |
|---|---|
| `WALL` | no-slip adiabatic wall |
| `FARFIELD` | free stream |
| `Symmetry-Y` | symmetry plane, and both side faces of 2-D meshes |
| `ONE_TO_ONE` | point-matched join; C-mesh wake cuts join a block to itself |
| `POLE_DIR1`, `POLE_DIR2` | collapsed edge; avoid where possible |
| `SLIP_WALL` | wall without friction (flat plate, upstream of the plate) |
| `INFLOW_TOTAL` | inflow with fixed total pressure and temperature (flat plate) |
| `OUTFLOW_PRESSURE` | outflow with fixed static pressure (flat plate) |

Every boundary face is covered exactly once. Only point-matched joins are allowed. Matching points must be bit-identical.

**`grid.json`**: case (holds the geometry name), level, cells per block and in total, first-cell height, largest growth ratio, quality results, `wall_names` (one entry per WALL line, in order) and the git commit.

Preferred orientation: j runs away from the wall, with the wall at jmin. 2-D side faces are kmin and kmax. All fine-level block dimensions in cells are divisible by 6 (the one-cell direction in 2-D excepted), so that keeping every second line gives `coarse` and a 3:2 rebuild gives `medium`.

### 5.5 Case file

```json
{
  "name": "crm_wb",
  "mach": 0.85,
  "reynolds": 5.0e6,
  "reynolds_length": 1.0,
  "temperature_K": 310.93,
  "alpha_deg": 2.2,
  "target_cl": 0.5,
  "target_cl_tolerance": 0.001,
  "force_equations": null,
  "turbulence": {"model": "SSTm", "k_over_a2": 9.0e-9, "mut_over_mu": 0.009},
  "reference": {"area": 3.90926, "chord": 1.0, "moment_center": [4.80747, 0.0, 0.64521]},
  "half_model": true,
  "sections_eta": [],
  "data_files": []
}
```

`target_cl` is null when the angle is fixed. `reference.area` is for the part that is meshed. For 2-D airfoils it is 1, because the span is 1; for the flat plate it is 2, the plate length, as in NASA's drag values. `sections_eta` lists the span stations to plot. When the equations are incompressible, `mach` is used only to convert `k_over_a2` to k/U∞².

### 5.6 Solver output

Each run folder holds:

- `status.json`: `converged`, `stalled`, `diverged` or `running`, plus iterations, time, equations, precision, device and commit.
- `history.csv`: `iter, res_rho, res_mom, res_energy, res_k, res_omega, cl, cd, cd_pressure, cd_friction, cm, alpha`.
- `forces.json`: final values, in total and per wall name.
- `surface.csv`: `wall_name, x, y, z, cp, cf, yplus` at wall cell centres.
- `fields.bin` with `fields.json`: float32 cell values and their layout.
- `sensor.bin`: float32 per cell, same layout; the refinement signal of section 6.3.

Command: `solver/bin/cfd --case cases/X.json --grid grids/X/fine --out runs/X/fine/ID --device gpu|cpu --precision single|double`.

## 6. Mesh plan

### 6.1 Sizes

| Case | Topology | Coarse | Medium | Fine | Far field |
|---|---|---|---|---|---|
| Flat plate | H | 3 k | 13 k | 52 k | as NASA |
| NACA 0012 | C, 1 block | 384×96 = 37 k | 512×128 = 66 k | 768×192 = 147 k | 500 chords |
| RAE 2822 | C, 1 block, then multi-block | 384×96 = 37 k | 512×128 = 66 k | 768×192 = 147 k | 100 chords or more |
| ONERA M6 | C around the section, wrapped at the tip | built: 1.50 M | built: 2.57 M | built: 4.97 M | 100 semispans if quality allows |
| ONERA M6, finer at the shocks | as above, same cell counts | built: 1.50 M | built: 2.57 M | built: 4.97 M | same |
| CRM wing-body | multi-block, O or C around the wing, joined to a body block | built: 1.86 M | built: 2.94 M | built: 4.98 M | 100 semispans if quality allows |
| CRM with tail | 18 blocks: the wing-body mesh with a patch around the tail | built: 2.46 M | built: 3.93 M | built: 4.94 M | same |
| CRM with tail, largest mesh, for display only | same 18 blocks | | | built: 14.25 M | same |

NASA's own NACA 0012 results use 896×256 cells. Our solver can also be compared on that size as an extra check. The fifth workshop's CRM mesh used five blocks [S6], which shows that a simple block layout is possible.

### 6.2 Wall spacing

First-cell height as a fraction of the reference length, for y+ = 1 at that height [estimate, flat-plate friction formula]:

| NACA 0012 | RAE 2822 | ONERA M6 | CRM |
|---|---|---|---|
| 4.5e-6 | 4.1e-6 | 2.0e-6 | 5.3e-6 |

Check: the sixth workshop recommends 0.001478 in for the CRM, which is 5.36e-6 of the reference chord [S12].

Fine meshes use 0.7 times these values in 2-D and 1.0 times in 3-D. Our first unknown is at the cell centre, so its y+ is half of that. Keep two or more equal cells at the wall and a growth ratio below 1.2, aiming for 1.15. Reaching 100 chords takes about 110 cells at 1.15, or 86 at 1.20. The 96 cells planned for the M6 therefore need a ratio near 1.2, or larger growth far from the body.

**Layers on the smaller 3-D meshes.** Halving the fine layers gives growth of about 1.4, which fails the gate and costs accuracy. Measured in 2-D (NACA 0012, Mach 0.8, 1.25 degrees, SST, same 384 cells along the surface and wake, 100 chords), drag in counts:

| Layers, first cell | Growth near wall / outside | Drag | Difference from 192 layers |
|---|---|---|---|
| 192, 2.25e-6 | 1.11 / 1.09 | 248.8 | |
| 96, 4.5e-6 (3-D fine) | 1.18 / 1.18 | 250.5 | +1.7 |
| 64, 6.75e-6 (old medium) | 1.29 / 1.28 | 258.8 | +10.0 |
| 88, 6.75e-6 (**new medium**) | 1.19 / 1.19 | 250.7 | +1.9 |
| 48, 9.0e-6 (old coarse) | 1.39 / 1.39 | 272.1 | +23.3 |
| 72, 9.0e-6 | 1.19 / 1.34 | 257.9 | +9.1 |
| 80, 9.0e-6 (**new coarse**) | 1.19 / 1.24 | 252.2 | +3.4 |

So 3-D meshes keep 96, 88 and 80 layers while surface cells still shrink by 1.5 and 2. The price: the three 3-D meshes no longer refine equally in every direction, so extrapolating drag to zero cell size is less rigorous there than in 2-D.

### 6.3 Where cells go

- Leading and trailing edges: about 0.1% of local chord. The workshop recommends this, and also 0.1% of semispan at the wing root and tip [S12]. In 3-D, 4.8 M cells may not reach all of these at once; record what was achieved.
- Shocks: streamwise spacing of 0.3-0.5% chord across the expected shock region.
- **Automatic refinement:** solve on the first mesh, write a sensor based on scaled pressure and velocity gradients, move the mesh lines toward high-sensor regions while keeping the cell count and topology, and solve again. One or two passes, with no person involved. Used from stage 2a on.
- Wake: follow the trailing edge with moderate spacing.

### 6.4 Method

C++ built with the installed clang, no packages needed (`mesh/README.md`): algebraic (transfinite) start, then elliptic smoothing with control of wall spacing and angle. For the CRM, build surface patches first, extrude the near-wall layer hyperbolically, then fill the outer blocks.

### 6.5 Quality gate, automatic

No negative volumes, also when checked by splitting cells into tetrahedra. Joins bit-identical. Every face covered once in the map file. Growth ratio ≤ 1.2 in the boundary layer. Smallest angle ≥ 20° in the near-wall region and ≥ 10° elsewhere, with exceptions listed by location. 3-D total < 5,000,000.

## 7. Dividing work between CPU and GPU

| Work | Where | Reason |
|---|---|---|
| Read mesh, face areas, volumes, wall distance | CPU, double | needs double; done once |
| Gradients, fluxes, sources, implicit sweeps, block-join copies on the fine mesh | GPU, single | largest and most regular work |
| Coarse multigrid levels | CPU or GPU, by measurement | small enough for CPU cache, where the GPU loses efficiency [S8] |
| Forces, convergence checks, CFL and angle control | CPU, double | small; can overlap the next GPU step |
| Output, plots, refinement of the next mesh | CPU | runs beside the GPU |

With shared memory nothing is copied between CPU and GPU, so a hand-over costs only synchronization. The solver team must measure three versions of the same step: CPU only, GPU only, and mixed. It reports the result even if the mix does not win. A flux kernel does more arithmetic per byte than our bandwidth test, so the outcome may differ.

**Nvidia:** kernels go in shared headers with a thin layer of macros, so the same flux and SST functions compile as C++, Metal and later CUDA. There is no Nvidia card here, so the CUDA version cannot be run or timed on this machine and is not part of any stage. A discrete card has its own memory, so the best split will be different there.

**Cost** [estimate; assumes half of measured bandwidth is reached, not a promise]:

| Data moved per cell per iteration | Speed | 4.8 M cells, 10,000 iterations |
|---|---|---|
| 1.5 kB | 43 M cells/s | 18 min |
| 3 kB | 22 M cells/s | 37 min |
| 6 kB | 11 M cells/s | 74 min |

Memory is about 2.9 GB at 150 values per cell for 4.8 M cells, so the largest mesh fits. The CRM needs several angles to reach the target lift, so allow for a few such runs per mesh.

## 9. What counts as passing

Fixed now, before results exist. A stage that fails is reported as failing; the limits are not moved to fit. The next stage may be prepared but is not declared passed first.

**Every stage:** residuals down at least 4 orders in single precision, or flat at the single-precision floor with forces steady; over the last 1,000 iterations CL changes by less than 0.001 and CD by less than 0.5 counts. Three mesh levels are run and the trend is shown.

| Stage | Passes when |
|---|---|
| 0 | Uniform flow stays uniform to round-off on a stretched, multi-block mesh. Observed order ≥ 1.8 for the mean flow with smooth manufactured solutions (turbulence advection is first order by choice). Flat-plate Cf at x = 0.97 within 2% of NASA's value for the same cell count. |
| 0, precision | On flat plate and NACA 0012, single and double differ by less than 0.5 counts in CD and 0.001 in CL. CPU and GPU agree equally well. |
| 1 | Compressible solver at Mach 0.15: CL within 2% and CD within 5% of NASA's SST results at 0 and 10°; within 3% and 8% at 15°. At 0°, \|CL\| < 0.001. Incompressible solver: CL within 3% of 1.066 and CD within 6% of NASA's at 10°. |
| 2a | CL within 0.03 of 0.743; shock within 0.03 chord of the measured position; pressure RMS error below 0.08 away from the shock; CD reported against WIND's 0.0121. |
| 2b | The 2a mesh split into blocks gives the same CL within 0.0005 and CD within 0.2 counts, with no visible step at joins. A truly multi-block layout agrees with 2a within 2% in CL and 5% in CD. |
| 3 | CL within 5% of 0.269 and CD within 8% of 0.0170 (allowing for the different turbulence model); shock within 0.04 chord at stations 0.20 to 0.90; both upper-surface shocks visible inboard and merging toward the tip. |
| 4a | At CL 0.500 ± 0.001 and Mach 0.85 on the fine mesh: CD between 240 and 270 counts; angle between 1.95 and 2.50°; CM between −0.130 and −0.095; drag falls smoothly as the mesh is refined. |
| 4b | Converged at the same lift; quality gate passed; tail loads and the change from 4a reported. No accuracy claim until test data for this shape have been matched to it. |

These limits are engineering judgement based on the spread in the sources, not published standards.

## 10. Main risks

| Risk | Response |
|---|---|
| CRM block layout around the wing-body corner and tip | start early; practise on the M6; use the published five-block idea; accept a simpler outer region |
| CRM IGES file uses surface types our reader lacks | list its entity types first; add only what is needed |
| Single precision stalls convergence in very thin cells | difference form of pressure, areas in double, CPU double run as judge; if needed, sums carried as two floats |
| CPU + GPU mix is no faster on shared memory | expected for memory-bound loops; divide by kind of work and report the measured result |
| SST predicts too much separation at the wing-body corner | report it; the workshop found the QCR correction helps some models [S12]; add only as a labelled option |
| 16 GB is exceeded by parallel work | lock file, 6 GB limit, three subagents per team |
| References measured with other models or conditions | stated beside each table and in every report |

## 11. Decisions and changes

| Date | Decision |
|---|---|
| 22 Dec 2026 | Half airplane with a symmetry plane, 4.8 M cells at most |
| 22 Dec 2026 | CRM wing-body is the validated final case; tail follows; engines and vertical tail left out for this study |
| 22 Dec 2026 | RAE 2822 uses NASA's Mach 0.729 / 2.31° data set, not Case 9 |
| 22 Dec 2026 | Artificial compressibility for the incompressible solver |
| 22 Dec 2026 | Mesh generator, checker and mesh figures are written in C++ instead of Python with numpy (section 6.4), so they need no downloads |
| 22 Dec 2026 | Grids are named by geometry, and shapes reach C++ code through `model/shapes/*.bsp` and `model/shape.hpp`; agreed by all three teams (sections 5.1, 5.3, 5.4) |
| 22 Dec 2026 | Boundary types `SLIP_WALL`, `INFLOW_TOTAL` and `OUTFLOW_PRESSURE` added for the flat plate; the solver team makes that mesh in `grids/flat_plate/` |
| 23 Dec 2026 | Coarse and medium 3-D meshes get 80 and 88 wall-normal layers instead of 48 and 64, after a 2-D drag test (section 6.2) |
| 23 Dec 2026 | Real M6 and CRM wing-body meshes built; table 6.1 now shows their cell counts. On the CRM the nose and tail cells are 0.11 and 0.23 chords on fine against a guideline of 0.02, to be improved before the version with tail |
| 24 Dec 2026 | Stage 2b layout: inner C region wrapped by an O-mesh, 3 blocks (`grids/rae2822_oc`: 35,424 / 62,976 / 141,696 cells). Near-wall cells are those of `grids/rae2822` |
| 24 Dec 2026 | Second CRM wing-body mesh, `grids/crm_wb_v2`, same blocks and cell counts: nose and tail cells on fine down from 0.11 and 0.23 chords to 0.03 and 0.06. The version with tail starts from it |
| 24 Dec 2026 | CRM mesh with tail built, `grids/crm_wbt`, all three sizes pass the gate. Coarse and medium compare with `crm_wb_v2` directly. Fine starts from a smaller wing-body mesh, `grids/crm_wb_v2/fine_tail` (3.76 M cells), because v2 fine leaves no room below 5 million: compare the drag of fine with that one |
| 24 Dec 2026 | Mesh revision for shock resolution. M6: `grids/onera_m6_shock`, same cell counts as `grids/onera_m6`, cells at the main shock 0.42% chord on fine instead of 0.90%, following the shock along the span |
| 24 Dec 2026 | Large display mesh. This lifts the 5 million limit for that one mesh (`grids/crm_wbt_display`, 14,254,224 cells; the solver team measured that 15 million fit) and for no other |
| 25 Dec 2026 | Largest airplane mesh built, `grids/crm_wbt_display/display`: 14,254,224 cells in 18 blocks, gate passed and `checkgrid.py` OK. Cells at the main wing shock are 0.31 to 0.55% of the local chord, against 0.7 to 1.2% on `crm_wbt` fine. Weak spot: growth up to 8.9 at the rear end of the tail tip cap (10.6 on fine). `mesh/bin/check` allows 15 million cells for this case only |

## 12. Sources

Opened and read for this plan:

- **[S1]** NASA Turbulence Modeling Resource (TMR): [SST equations](https://tmbwg.github.io/turbmodels/sst.html), read from the page's own equation text; [flat plate, SST](https://tmbwg.github.io/turbmodels/flatplate_sst.html) and its convergence data file.
- **[S2]** TMR: [NACA 0012 case](https://tmbwg.github.io/turbmodels/naca0012_val.html), [SST results](https://tmbwg.github.io/turbmodels/naca0012_val_sst.html), and the CFL3D and Ladson data files.
- **[S3]** TMR: [compressible RANS equations](https://tmbwg.github.io/turbmodels/implementrans.html) and [notes on running the cases](https://tmbwg.github.io/turbmodels/noteonrunning.html).
- **[S4]** NASA Glenn, NPARC archive: [RAE 2822](https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf.html), [study 4](https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf04/raetaf04.html) with its measured pressures and force listing, and [study 5](https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf05/raetaf05.html).
- **[S5]** TMR: [ONERA M6 case](https://tmbwg.github.io/turbmodels/onerawingnumerics_val.html), [SA results](https://tmbwg.github.io/turbmodels/onerawingnumerics_val_sa.html) and force data file; [NPARC M6 page](https://www.grc.nasa.gov/www/wind/valid/m6wing/m6wing.html).
- **[S6]** Morrison, [Statistical Analysis of CFD Solutions from the Fifth AIAA Drag Prediction Workshop](https://ntrs.nasa.gov/api/citations/20130003238/downloads/20130003238.pdf): conditions, mesh sizes, tables 1, 3 and 4.
- **[S7]** NASA CRM site: [model description](https://commonresearchmodel.larc.nasa.gov/home-2/high-speed-crm/experimental-approach/model-description/), [IGES files](https://commonresearchmodel.larc.nasa.gov/geometry/iges-files/), [tunnel results](https://commonresearchmodel.larc.nasa.gov/experimental-data/ntf-experimental-results/).
- **[S8]** Nguyen, Castonguay, Laurendeau, [GPUs Accelerated Three-Dimensional RANS Solver on Multiblock Grids](https://www.iccfd.org/iccfd10/papers/ICCFD10-057-Paper.pdf), ICCFD10, 2018: selected sections and tables.
- **[S11]** TMR copy of NASA's [neutral map file documentation](https://tmbwg.github.io/turbmodels/nmf_documentation.html).
- **[S12]** Tinoco and others, [Summary of Data from the Sixth AIAA Drag Prediction Workshop](https://ntrs.nasa.gov/citations/20170001397): selected sections, meshing guidelines and table 3, from NASA's text version.

Seen only as search extracts, not opened:

- **[S9]** Rogers and Kwak, [upwind scheme for the incompressible equations](https://ntrs.nasa.gov/api/citations/19890014740/downloads/19890014740.pdf) and related NASA reports. The solver team should read these before writing the incompressible flux.
- **[S10]** [Gurney-flap study](https://arxiv.org/pdf/1809.06975) quoting RAE 2822 Case 9.

Not reached: AGARD AR-138, the original report for RAE 2822 and ONERA M6 (server timed out), and Menter's 1994 paper (we used NASA's statement of it).

From memory: the finite-volume choices in section 4.3 where no source is given, the β range, the Case 6 identification and the Prandtl-Glauert correction.
