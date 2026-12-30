# Physical-time LES with moving immersed walls

This CPU path solves low-Mach, single-phase, isothermal flow in three dimensions. It advances in physical time and exposes a reversible candidate step so an external structural solver can converge wall motion and load together. It uses Cartesian lattices, the ASTRA vector types and the ASTRA CPU dispatcher on Apple Silicon. The existing steady finite-volume and Metal builds are unchanged.

`Flow` uses one uniform grid. The experimental [fixed 2:1 refinement box](REFINEMENT.md) keeps one fine grid around the entire body and advances a coarser exterior every two steps. It supports sharp or diffuse walls. Check the wave, wake and gust errors before choosing its location. Run `make -C les check-refinement PYTHON=python` for the short tests or `make -C les refinement PYTHON=python THREADS=1 OUT=../runs/box` for matched comparisons with uniform fine.

The [verification record](VALIDATION.md) documents analytical errors, measured refinement and limitations, including the original coarse-grid miss for the moving sheet. It compares the [Taylor–Green energy history](results/tgv_comparison.csv) and [cylinder wake](results/cylinder_summary.csv) with independent simulations.

Use this model for resolved unsteady flow at low speed. Shock waves, transonic buffet, thermal effects, wall functions, moving body-fitted grids and a material model are outside its scope. The subgrid model does not by itself establish that a particular mesh resolves the important eddies or near-wall scales. See the [numerics](METHOD.md) before interpreting loads.

## Run a short check

From the ASTRA root, use C++20 and a Python 3.9+ environment with NumPy installed.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install "numpy>=1.24"
make les
make check-les PYTHON=python
make -C les sample PYTHON=python THREADS=2
cat runs/les/tgv32/summary.json
```

`make -C les help` lists the targets. The CPU library is `les/build/libastra_les.so`, including on macOS. The standard ASTRA executable accepts the earlier steady cases. To use LES from a different working directory, add the absolute path of this `les` directory to `PYTHONPATH`.

The sample is a coarse 32³ Taylor–Green vortex through ten convective times. It writes `history.csv`, a comparison with independently published data in `comparison.csv`, and operating conditions and errors in `summary.json`. A new output folder is required for each repeat, for example `make -C les sample OUT=../runs/repeat`.

## Exchange one physical step

Use `trial` for the default diffuse marker method below. For a thin wing or a closed surface with excluded interior fluid, use the [sharp triangular wall](SURFACE.md). For a [sealed internal fluid](CAVITY.md), use a separate uniform grid with `set_surface(..., interior=True)`. All three choices support repeated force and motion trials at a single physical time level.

```python
import numpy as np
from astra_les import Flow

# SI units. A periodic-span sheet moves tangentially in a fluid initially at rest.
dx = 0.01
shape = (16, 8, 40)
points = np.indices((16, 8, 1)).reshape(3, -1).T * dx
areas = np.full(len(points), dx**2)
wall = np.zeros_like(points)

with Flow(shape, dx=dx, dt=0.0005, rho=1.2, nu=1.5e-5,
          cs=0.16, boundary="periodic") as flow:
    wall[:, 0] = 0.1
    f1 = flow.trial(points + wall*flow.dt, wall, areas)
    assert flow.step == 0
    # An FSI controller would use f1 to compute another wall guess here.
    wall[:, 0] = 0.09
    f2 = flow.trial(points + wall*flow.dt, wall, areas)
    print(f2.sum(axis=0), flow.diagnostics()["slip_rms"])
    flow.commit()
    assert flow.step == 1
    print(flow.time, flow.fields()["velocity"].shape)
```

Each `Flow` is an independent domain. Group *all* its immersed surfaces in one call using arrays of positions and wall velocities at the proposed new time, shape `(markers, 3)`, and current areas, shape `(markers,)`. Components follow x, y, z. The returned `(markers, 3)` forces act **on the solid**, in newtons. They already include the quadrature weighting. A call with no arguments prepares unforced flow.

* `trial` performs one unforced predictor from the committed state and corrects it for the proposed motion. Later trials restore the touched sites and recompute the correction, including new marker positions and support. The committed state stays fixed. Failed trials invalidate the candidate.
* `commit` accepts the latest successful candidate by swapping buffers. Call it only after successful trials for every participant and after convergence of motion and load. `rollback` discards the candidate without advancing time. A controller must roll back *every* participating domain if any one fails.
* `step`, `time` and `inlet_velocity` describe the committed level. `diagnostics()` returns the current candidate if pending, else the committed diagnostics. The output includes total reaction `force`, area-weighted `slip_initial_rms` and `slip_rms`, peak `slip_max`, and interface energy terms `ib_body_work` and `ib_fluid_energy_change`. Slip is measured in m/s. The energy terms in joules cover the immersed correction only.
* `fields()` copies committed `density` (kg/m³), gauge `pressure` (Pa), `velocity` (m/s), and `nu_sgs` (m²/s). The viscosity is evaluated at collision, before diffuse forcing or with the sharp-link corrections. Shapes are `(nx, ny, nz)` or `(nx, ny, nz, 3)`. `initialize(velocity, density=None)` sets equilibrium populations from fields of these shapes at step zero.
* `flow.probes([[0, 0, 0], [4, 2, 3]])` reads just the listed committed sites. Pass an integer `(n, 3)` array of zero-based indices in x, y, z order. Velocity has shape `(n, 3)`, each scalar has shape `(n,)`, and names and units match `fields()`. Repeated indices retain their order. Out-of-bounds indices raise `IndexError` even on periodic axes. Probes use no interpolation and allocate space proportional to the number requested.
* `flow.save(path)` writes a committed checkpoint atomically, including all populations, parameters, step and diagnostics. A pending candidate is excluded. Use `Flow.load(path, threads=None)` for a trusted local checkpoint. Restart a coupled system from a matched solid checkpoint at the same step. To branch a solution, use restarts instead of copying a live native handle.

### Choosing a diffuse marker kernel

`Flow(..., marker_kernel="roma")` uses the original three-point rule on each axis. For planar layers known to coincide with the grid, `marker_kernel="linear"` uses trilinear weights with at most eight sites. Alignment reduces smoothing, but the response changes with offset. When a layer crosses grid lines the slope of its weights changes abruptly. Check the [sheet comparisons](VALIDATION.md#marker-alignment), force spectrum and offset sensitivity before using linear transfer on moving surfaces.

For sensitivity to the location of a marker between grid lines, try `marker_kernel="bao5"`. This [five-point kernel](METHOD.md#immersed-projection) has three continuous derivatives, a fixed second moment and a fixed sum of squared weights in each axis. It uses up to 125 grid entries per marker. Its wider support increases the interaction across a thin object. Compare pressure, slip and integrated forces under refinement. See the [measured effect on marker and layer loads](VALIDATION.md#marker-alignment).

Read the choice from `flow.config.marker_kernel`. Original configurations and checkpoints omit the key and restore as `"roma"`. Linear and five-point runs record the choice. WALE explicitly stores the kernel for all three choices. The operator applies to all markers in a flow. For sharp walls use the default configuration and attach the skin with `set_surface`. Rebuild the library and restart Python before requesting a non-default kernel.

### Sharp triangular walls

Attach an outward-oriented, welded surface once after optional initialization. Use zero-based triangle indices, absolute positions in metres and endpoint velocities in m/s. Every sharp trial returns integrated nodal forces on the body in N. By default the sharp surface excludes the interior. Use dry structural inertia and add the load from each independently modeled cavity once.

```python
import numpy as np
from astra_les import Flow
from surface_study import ring

h = .01
points, triangles = ring(.05, h, 96)
points += [.2, 0., .2]
v = np.zeros_like(points)
v[:, 2] = .04
with Flow((41, 1, 41), h, .0005, 1.2, 1.5e-5, boundary="periodic",
          collision="recursive") as flow:
    flow.set_surface(points, triangles, periodic_y=True)
    nodal_load = flow.trial_surface(points + flow.dt*v, v)
    flow.commit()
    active = ~flow.solid_mask()
    print(nodal_load.sum(axis=0), flow.diagnostics()["ib_body_work"])
```

Here `periodic_y=True` selects the uncapped section of span `dx` required for `ny=1`. A three-dimensional body uses a closed skin with `periodic_y=False`. Leave at least 2.5 lattice intervals from every outside site plane, except across the periodic section. The [sealed-volume study](CAVITY.md#independent-checks) checks pressure work, moving boundaries and shear decay. The [geometry rules and diagnostics](SURFACE.md#using-a-sharp-wall) include limits on motion, cell transitions, restart and momentum balance.

## Choose a domain

`Flow(shape, dx, dt, rho, nu, ...)` requires a spacing in m, a step in s, a reference density in kg/m³ and molecular kinematic viscosity in m²/s. All axes share the same spacing. Use integer dimensions `(nx, ny, nz)` with at least four sites in x and z, at least one in y and fewer than 2³¹ sites in total. Site `(0,0,0)` is at `origin`, default `(0,0,0)` m. The default `velocity` is zero in all three components.

| Option | Default | Meaning |
| --- | --- | --- |
| `boundary` | `"open"` | Velocity at x-min, gauge pressure zero at x-max, periodic y and z. `"radiation"` replaces the fixed pressure with a characteristic outlet. `"periodic"` wraps all axes. `"channel"` imposes a parabolic inlet and stationary no-slip z walls. |
| `collision` | `"regularized"` | Second-order projection. `"recursive"` also reconstructs the six independent third moments. |
| `sgs` | `"smagorinsky"` | Fixed subgrid closure. The optional [WALE model](WALE.md) uses resolved velocity gradients on uniform periodic, open and radiation grids with free or exterior flow. |
| `cs` | 0.16 | Smagorinsky coefficient. Set to zero to disable Smagorinsky. |
| `cw` | `None` | Required with `sgs="wale"` and `cs=0`. The [comparison](WALE.md#measured-comparisons) uses `cw=0.5`. |
| `hrr` | `None` | Experimental [defect weighting](WALE_MODES.md) for `collision="recursive"` and `sgs="wale"`. Select `"defect"` and inspect `flow.hrr_weights()` after a commit. Include `hrr="defect"` in `grid_bytes` for the extra 16 bytes/site. |
| `ib_iterations` | 3 | Direct-forcing passes within each trial. Separate from external coupling iterations. |
| `threads` | 1 | Maximum worker count for the lattice predictor. |
| `ramp_steps` | 0 | Positive N starts at rest and scales the inlet by a half cosine from zero to one over N steps. |
| `gust_amplitude`, `gust_frequency` | 0, 0 | Peak z-velocity increment in m/s and frequency in Hz. The sine starts at zero at time zero and shares the ramp. |
| `gust_cycles` | 0 | Zero gives continuous forcing. A positive integer stops the gust at that many periods from time zero. |

The optional gust prescribes a spatially uniform **inlet** signal. The solver transports it to the wing. It is useful to separate a forced response and subsequent free response by measuring the local flow as well as the command. A periodic response under sustained forcing alone is insufficient evidence for flutter.

### Choosing a collision model

For low-viscosity gust studies like the [Re = 40,000 comparison](STABILITY.md), use `collision="recursive"` and test an empty domain first. At a lattice speed of 0.06 and molecular relaxation time $\tau_0=0.500072$, the default model amplifies short shear waves in periodic flow. The [recursive update](METHOD.md#recursive-regularization) suppressed that effect in the empty-domain test. Some oblique and faster flows still have growing modes. Always check spectra, grid and time-step dependence, including local velocities near the body. The outlet choice controls a separate source of pressure reflections.

Both choices use the same viscosity, SGS closure and lattice size. `flow.config.collision` records the setting. Checkpoints restore it automatically. Earlier checkpoints use `"regularized"`. Rebuild the library and restart Python before requesting the new mode.

### Radiation outlet

Choose `boundary="radiation"` for the same velocity inlet, ramp, gust controls and transverse periodicity as `"open"` with a less reflective x-max boundary. The [characteristic method](METHOD.md#radiation-outlet) transports pressure and velocity disturbances out of the box and relaxes toward zero mean gauge pressure. Instantaneous exit pressure can differ from zero. Leave adequate downstream space for the wake. A reversal that persists at the outlet needs a longer domain or another boundary model.

One acoustic crossing takes `sqrt(3)*(nx-1)` lattice steps. Check the decay of startup pressure and speed perturbations before measuring physical responses. Low frequencies, oblique disturbances and vortices can still reflect. The prescribed velocity inlet also reflects acoustic waves. [Measured pulse, ramp, gust and vortex comparisons](VALIDATION.md#radiation-outlet) are reproducible using `make -C les outlet PYTHON=python OUT=../runs/comparison`. To include both outlet scratch planes in a memory estimate, call `Flow.grid_bytes(shape, boundary="radiation")`, which adds 64 bytes per outlet site. Rebuild and restart Python after upgrading from an earlier library.

### Plane channel

For a channel with height `H = nz*dx`, choose `origin_z = dx/2` to put the no-slip walls at zero and H. The x velocity command `mean_U` is the continuum bulk mean of the parabolic profile. At site k set `eta=(k+0.5)/nz`. The inlet speed is `6*mean_U*eta*(1-eta)`, multiplied by the same optional ramp. The `inlet_velocity` property reports the ramped mean command. A zero ramp length initializes this profile throughout the domain. A positive ramp length starts the entire flow at rest. The peak guard uses the centerline value `1.5*mean_U`. Channel mode requires zero y and z inlet commands and disables gusts. The x-max plane has zero gauge pressure. The y direction stays periodic.

```python
from astra_les import Flow

dx = 1.0 / 24
with Flow((49, 1, 24), dx, 2*dx**2, rho=1.2, nu=0.05, boundary="channel",
          velocity=(0.05, 0, 0), origin=(0, -dx/2, dx/2), cs=0, ramp_steps=576) as flow:
    flow.trial()
    flow.commit()
    print(flow.inlet_velocity, flow.probes([[0, 0, 11]])["velocity"])
```

Channel marker support requires `0.5 < (z-origin_z)/dx < nz-1.5` for Roma, `1.5 < (z-origin_z)/dx < nz-2.5` for Bao5 or `0 <= (z-origin_z)/dx <= nz-1` for linear transfer as well as the x clearance below. A trial violating the z bound fails before the marker stencil can wrap around a wall. Immersed walls cannot touch fixed channel walls.

### Resolution and memory

Choose `|U| dt / dx` around 0.04 initially. The API rejects peak inlet norms above 0.1 in lattice units, including gust extrema. Ensure enough time samples per motion period. Check density fluctuations and peak local Mach number. Set an open boundary well away from the body and test for reflections. On periodic axes allow physical clearance from images and vary that clearance in sensitivity studies. A one-plane y dimension represents homogeneous planar flow and suppresses all spanwise modes.

For diffuse walls, set marker spacing near one lattice interval. The open-boundary support check requires `1.5 < (x-origin_x)/dx < nx-2.5` for Roma, `2.5 < (x-origin_x)/dx < nx-3.5` for Bao5 or `1 <= (x-origin_x)/dx <= nx-2` for linear transfer throughout the motion. Leave more space for accuracy. Avoid gaps, sharp curvature below the spacing, and unresolved opposite surfaces. Report the measured slip even when the external FSI residual is small.

`Flow.grid_bytes(shape)` counts two populations-and-SGS buffers, a support index and per-row flags. Budget approximately 324 bytes per site plus marker and support scratch, Python arrays and snapshots. Use `Flow.grid_bytes(shape, boundary, sgs="wale")` for WALE, which adds 24 bytes per site. A full restart adds 160 bytes per site during writing. One million sites need roughly 309 MiB for the default persistent grid or 332 MiB with WALE. Adding `hrr="defect"` to WALE raises those last figures to 168 bytes/site of checkpoint data and 347 MiB of persistent grid per million sites.

## Verification and studies

The short suite checks a separate tensor implementation, periodic and open boundaries, a ramped gust, transaction recovery, exact restart, force and torque conservation, work, and analytical unsteady motion. For larger studies use a fresh output path and run the cases sequentially. The [sharp-wall studies](SURFACE.md#reproduction) use recursive collision and Matplotlib. Run them separately with `make -C les surface PYTHON=python THREADS=1 OUT=../runs/walls`.

```sh
make -C les study PYTHON=python THREADS=2
make -C les stability PYTHON=python OUT=../runs/comparison
# Or run the cases individually, including additional resolutions.
python les/analytic.py --out runs/refinement
python les/taylor_green.py --cells 64 --threads 2 --out runs/tgv64
python les/cylinder.py --cells 16 --estimate
python les/cylinder.py --cells 16 --threads 2 --out runs/cylinder16
```

The `study` target runs the analytical refinements, 64³ Taylor–Green test and 16-site-per-diameter cylinder. Larger runs can take minutes or longer. `--estimate` gives the cylinder grid allocation and step count before a run. Use `--end 1` and a separate folder for a timing pilot. The short pilot cannot estimate a shedding period.

`sample`, `outlet`, `study` and `verify` accept `COLLISION=recursive` or the default `COLLISION=regularized`. The individual study scripts and `validation_report.py` use `--collision recursive` or `--collision regularized`. Reports require matching models for all input studies. The `stability` target compares both models. Use `python les/stability_study.py --plot --out runs/stability` to include its figure.

To repeat the [default studies](VALIDATION.md#reproduction), including the 128³ Taylor–Green run, the larger cylinder domain and figure generation, install Matplotlib 3.6+ and use `make -C les verify PYTHON=python THREADS=4 OUT=../runs/verification`. Allow at least 2 GiB of available memory and a fresh output directory. The full runs can take considerably longer on a single thread. The [recursive checks](STABILITY.md#reproduction) use a separate output path.

* **Oblique wave.** The transverse velocity varies as a convected sinusoid with analytic viscous decay. Grid refinement follows a diffusive time-step scaling.
* **Moving immersed sheet.** One periodic sheet has a fluid face on each side. The harmonic shear force and velocity amplitudes and phases are compared with an exact Stokes solution. The test moves material markers through the periodic seam.
* **Plane Poiseuille flow.** A quiescent channel develops with a parabolic inlet, fixed outlet pressure and half-way bounce back on both z walls. The solver checks the resulting profile and axial pressure gradient against the analytical solution.
* **Taylor–Green.** The [HiOCFD case](https://how5.cenaero.be/sites/how5.cenaero.be/files/2025-01/BS1_TaylorGreenVortexRe1600_0.pdf) at Re = 1600 uses a periodic cube, subsonic velocity and a matching pressure perturbation. The script reports density-weighted energy, its decay rate, enstrophy and SGS viscosity. The comparison samples are estimates from the black 768³ pseudo-spectral curve in [van Rees et al., Fig. 8](https://doi.org/10.1016/j.jcp.2010.11.031). [The extraction script](reference_tgv.py) records source, checksum and axis maps. Overlapping panel estimates agree to within 0.00001 at the selected times. Energy is sampled every 0.05, with centered derivatives and one-sided endpoint differences. Startup t = 0 is excluded from the RMS discrepancy. The script is a reduced comparison, with no claim of completing the full workshop protocol.
* **Cylinder.** Fixed circular body at Re = 100, molecular viscosity alone, a small perturbation in the initial field, and a steady inlet thereafter. Compare mean drag, RMS lift and shedding Strouhal number against the independent overset calculation in [Aarnes et al., Table 1](https://arxiv.org/pdf/1806.06776#page=14). Their 50D by 50D domain uses characteristic open boundaries. The default run uses a smaller 24D by 16D domain, one homogeneous span plane and the pressure/velocity boundaries above. Increase `--height` and both axial extents to check confinement. The `settled` field screens time history only. It requires at least five complete positive-slope zero-crossing cycles, period variation below 5%, agreement of lift RMS between window halves within 5% and agreement of time and spectral frequency estimates within 5%. It does not certify force accuracy.
