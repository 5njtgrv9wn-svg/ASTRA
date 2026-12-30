# Sharp moving walls for ASTRA LES

Use `set_surface` when a closed thin part or airfoil needs separate treatment of its two faces. In default exterior mode the solver traces each lattice link to the actual triangle crossing, excludes the solid interior and returns integrated nodal reactions. It retains the [physical-time flow solver](METHOD.md), boundary choices and same-step trial protocol. The diffuse `trial` method remains the default.

The [checks below](#measured-results) cover geometry, power, conservation, shear and prescribed motion. The finite-wing test deliberately drives cells in and out of the solid on a coarse grid. Its force variation illustrates a limitation for flutter studies. It does not determine a flutter speed.

## Using a sharp wall

Build with `make les` and restart Python after replacing a loaded native library. The [example](README.md#sharp-triangular-walls) runs a periodic section. For an external structural solver, use the following sequence.

1. Construct a separate `Flow` for each independent fluid state. Optionally call `initialize` first. At step zero call `flow.set_surface(points, triangles)` with a welded, closed, outward-oriented surface. Supply a float `(N,3)` array of coordinates in metres and a zero-based integer `(M,3)` array of indices. Group components sharing one fluid into a single indexed mesh. Each vertex must occur in a face.
2. For each FSI iteration call `F = flow.trial_surface(x, v)`. Supply absolute positions and endpoint velocities in m/s, in the same order as the initial vertices. The result has shape `(N,3)` and acts **on the solid** in N. Apply it once with no further area factor. Use the dry structural inertia. There is no co-moving fluid to subtract from the structure.
3. A trial computes a complete candidate and leaves the accepted state intact. A subsequent trial restores the previously touched predictor sites before applying the new geometry, velocities and link history. The free-flow predictor can be reused for all iterations in one step. A failed trial invalidates its candidate. Roll back all participants on failure with `rollback()`. After convergence of the force and kinematic residuals, call `commit()` on each participant. It swaps buffers and accepts the geometry and reflection history.
4. `diagnostics()` describes the latest successful candidate when pending, otherwise the committed state. `fields()`, `probes()`, `solid_mask()` and `save(path)` always use the committed state. The mask is true for excluded sites. Ignore the placeholder populations there, including when computing derivatives at a surface. A sharp checkpoint uses version 4 and includes the vertices, topology, section mode, reference density and reflected populations. `Flow.load(path)` accepts a trusted local checkpoint and can immediately take a new `trial_surface`. Diffuse checkpoints continue to use version 3.

### Geometry and resolution

* For a three-dimensional body keep `periodic_y=False` and include all end faces. For `ny=1` set `periodic_y=True`. Provide the side triangles alone on a straight extrusion with matching x,z rings at `origin_y - dx/2` and `origin_y + dx/2`. Paired velocities must agree and have zero y component. Combine paired nodal loads for each section degree of freedom. These loads represent a span of one `dx`. Scale by physical span divided by `dx` only when extrapolating a homogeneous section.
* Leave at least 2.5 grid intervals from every outside lattice site plane, including periodic seams, except along the homogeneous section axis. Keep displacement below half a cell in each component per accepted step. Keep the wall speed norm below 0.2 in lattice units and use the tighter accuracy guidance in [the method](METHOD.md#failure-limits-and-interpretation). Approach guards with refinement and smaller motion increments.
* A closed skin requires oppositely directed pairs of incident edges. Zero-area, unwelded and open triangles can invalidate a step. Crossing and winding checks catch many inconsistent meshes. A full self-intersection search and contact mechanics are outside this method. Keep topology fixed and do not intersect faces or move through other solids.
* A link can cross both sides of a thin part between two fluid sites. Each end sees its own nearest face. This resolves a distinct obstruction even when there is no enclosed lattice site. A feature missing all lattice lines has no resolved fluid load. Gaps smaller than a lattice spacing may contain no fluid sites. Refine the mesh and flow grid together. Use separate fluid states where pressure or mass must remain independent.
* The default `trial` and `trial_surface` are mutually exclusive on a given `Flow`. The marker iteration count `ib_iterations` applies only to `trial`. Different domains may use different methods. A sharp exterior skin represents the outside of solid material. Use a [separate interior grid](CAVITY.md) per sealed cavity, with `interior=True` and the surface oriented outward from the enclosed fluid. This reverses the active side and the sign of the swept volume. A single mass correction cannot keep separate fluids independent. Open tubes that meet a domain boundary require a different treatment.
* `Flow.grid_bytes` estimates the base grid. Also allow for a compact occupancy box, link intersections, two geometries, a copy of predictor values at touched sites including solid sites, and temporary memory for the Python arrays. Geometry is reused when vertex coordinates are unchanged. Changing occupancy can be more expensive than changing wall velocity alone.

### Diagnostics

`step`, `time`, `force`, `inlet_velocity` and `gust_z` have their usual SI meanings. Sharp-wall diagnostics have these additional entries.

| Key | Meaning |
| --- | --- |
| `markers`, `sites`, `links` | Number of vertices, distinct fluid sites with cut links and directed cut links |
| `fallback_links` | Number of short links using half-way reflection because the second donor was blocked |
| `solid_sites`, `covered_sites`, `uncovered_sites` | Current occupancy and transitions relative to the committed geometry at the start of the step |
| `solid_volume` | Volume excluded from this grid in m³ |
| `fluid_volume` | Interior mode only, actual fluid volume from triangles in m³ |
| `surface_reference_density` | Mean initial exterior density in kg/m³ |
| `wall_mass_error`, `wall_mass_correction` | Wall contribution to mass drift before correction and its signed correction, in kg per step |
| `wall_transport_impulse` | Change of control-volume momentum and wall transport in N s, separate from the body force |
| `ib_body_work` | Endpoint reaction work in J, accumulated at the wall before distribution to vertices |

Diffuse slip and `ib_fluid_energy_change` diagnostics do not have sharp counterparts. The sharp method reconstructs incoming populations at surface links and recomputes the local collision, including the last SGS viscosity. Neither a zero FSI residual nor an exact power transfer proves that wall shear is resolved.

The optional [WALE closure](WALE.md#wall-stencils-and-trials) uses the prescribed velocity at intercepted links, including a thin sheet between two fluid sites. It also updates one ring of neighboring collisions at each exterior-wall trial. See the [rotating annulus comparison](WALE.md#sharp-rotating-annulus) for the effect of wall rotation.

## Cut links and load transfer

Quantities in this section are in lattice units. Length, speed, force and impulse scales are $h$, $h/\Delta t$, $\rho_0h^4/\Delta t^2$ and $\rho_0h^4/\Delta t$. [Geometry](skin.h) and [wall update](surface.h) are independent of the Python wrapper.

### Geometry and time interpolation

Project each oriented face along each of the nine undirected D3Q19 lines. For a direction $d$ with primary component $d_a=1$, projected coordinates $x_j-d_j x_a$ for $j\ne a$ remain constant along a line. Integer pairs in this projection identify candidate lines. Triangle barycentric coordinates give the intersection, fraction, and wall velocity on each cut. Oriented crossings along z determine solid occupancy. The code checks reciprocal obstruction of fluid endpoints and all fluid-to-solid links. A deterministic displacement below $10^{-8}h$ breaks ties at edges and vertices. It retries a different displacement if crossing checks fail.

Let $d$ point from the active node $x$ towards the wall and let $q\in[0,1]$ be the intersected fraction. Set $f=f_d^*(x)$, $B=f_d^*(x-d)$, $C=f_{-d}^*(x)$ using post-collision populations. At local density $r$ and interpolated wall velocity $u_b$, use $D=f_{-d}^{eq}(r,u_b)-f_d^{eq}(r,u_b)$, including the cubic equilibrium terms when using recursive collision. The spatial reflection is

$$
g_s =
\begin{cases}
2q f +(1-2q)B+D,&q<1/2,\\
[f+(2q-1)C+D]/(2q),&q\ge 1/2 .
\end{cases}
$$

For $q<1/2$ with an obstructed donor behind $x$, use $f+D$. This is the linear [Bouzidi, Firdaouss and Lallemand interpolation](https://doi.org/10.1063/1.1399290) with a wall term chosen to preserve the selected moving equilibrium.

For a persistent cut, the incoming population is $g=(g_s+g_{\rm previous})/2$. Store the reflected population before collision, indexed by the directed lattice link. At startup use the initial opposite population. The convex combination adapts the time interpolation in [Zhao and Yong, Eqs. 11–13](https://arxiv.org/pdf/1712.08288#page=6) to a two-site spatial rule. It introduces a time lag on the scale of one step. The blend is inside the update and affects the flow. There is no post-processing filter on the transferred force.

For a newly obstructed link with two previously active endpoints use $g=(g_s+f_{-d}^*(x+d))/2$. If the old neighbor is being covered, its committed population contributes before removal. Otherwise a new cut without usable history uses $g_s$. On release into two active endpoints, blend the last reflection with free streaming, including a refilled neighbor. Call the difference from free streaming $\delta m$. Transfer $(d+u_b)\delta m$ at the previous intersection's material coordinates using the current nodal velocities. These symmetric half-step changes are specific to ASTRA. They approximate the transition time and leave some force spikes.

### Refill, mass and momentum

At a fresh exterior site, find the closest triangle point. For each unblocked direction to a donor that remained active, take the positive projection $s$ on the outward unit direction to the fresh site. With wall distance $\ell$, interpolate its target velocity as $u_b+\ell(u_{\rm donor}-u_b)/(\ell+s)$. Average post-collision populations with weights proportional to $w_i s$ and set momentum from the density-weighted target velocities by an equilibrium difference. This keeps the donor stress and updates recursive third moments consistently. A missing donor fails the trial. Refill can launch pressure waves even with accurate mass accounting. [Marson et al., moving-boundary discussion](https://arxiv.org/pdf/2009.04604#page=16)

The lattice-line search translates the skin by a tiny, deterministic offset to classify intersections on edges and vertices. The geometric foot for refill uses the original triangles. A site classified as newly exterior can therefore still lie just inside its nearest nominal face. Only if its distance is within the translation used for that particular raster and its direction points into the triangle, use zero normal distance and the winding's outward normal for refill. This keeps a contact from selecting donors on the solid side. Retain all link, occupancy and surviving-donor tests. A newly uncovered gap without a connected exterior donor still stops the step.

The following momentum exchange uses the moving wall as a local frame. [Wen et al., Eq. 5](https://arxiv.org/pdf/1303.0625#page=7) and [Giovacchini and Ortiz](https://doi.org/10.1103/PhysRevE.92.063302) discuss force and control-volume conventions for moving boundaries.

$$
J(d,f,g,u_b)=(d-u_b)f-(-d-u_b)g .
$$

A uniform moving equilibrium can give nonzero local link loads even if the total vanishes. Take $r_*$ as the initial mean exterior lattice density and $\bar u$ as the area-weighted mean wall velocity on the proposed skin. Define $H_d=f_d^{eq}(r_*,\bar u)$. Subtract $J(d,H_d,H_{-d},\bar u)$ linkwise and integrate the reference gauge pressure $p_*=(r_*-1)/3$ on the triangles directly, adding $-p_* A n/3$ to each of the three vertices of each face. Here $n$ points out of the solid. The reference exchanges cancel in opposite directions over the closed set of cuts, and uniform pressure gives zero resultant on a closed body. A co-moving fluid at zero gauge pressure therefore produces zero local and global reaction up to roundoff.

If $N_j$ are the barycentric weights, $u_b=\sum_j N_j v_j$. Scatter each reaction using those same weights. This preserves the total load, moment of the transferred force about the intersection and endpoint virtual power. The numerical check compares $\Delta t\sum_j F_j\cdot v_j$ to `ib_body_work`. It checks the kinematic transfer. It does not imply that the full fluid step conserves kinetic energy.

Interpolated curved boundaries can leak mass, especially at high Reynolds number. [Sanjeevi, Zarghami and Padding](https://doi.org/10.1103/PhysRevE.97.043305) The corrected quantity in a periodic domain is

$$
M=\sum_{\rm active} r + r_*(N_{\rm solid}-V_{\rm solid}) .
$$

Here $V_{\rm solid}$ is in units of $h^3$. Using the actual volume prevents a whole cell of spurious mass change when a moving surface passes a grid point. The provisional wall contribution is the sum of $g-f$ and released $\delta m$ over links, plus $(r-r_*)$ for each new site, minus $(r-r_*)$ for each covered site, and $r_*(V_{\rm old}-V_{\rm new})$. Subtract this imbalance uniformly from the rest populations of the cut fluid sites before collision. The correction has zero momentum. This is a global wall balance. It does not impose local flux conservation in individual cut volumes.

For periodic flow with $P=\sum_{\rm active}ru$, the measured balance in physical units is

$$
P^{n+1}-P^n+\Delta t\sum_j F_j = I_{\rm transport}.
$$

The transport impulse contains momentum added at exposed sites, momentum removed at covered sites, and the sum of $u_b$ times each reflected or released population difference. It is reported separately. Do not add it to the structural load. Open boundaries and channel walls have additional mass or momentum fluxes. The method does not reconstruct a full exterior torque or energy flux balance for such domains.

## Measured results

The [study driver](surface_study.py) uses SI inputs, double precision, `collision="recursive"` and a single worker in the published runs. The short [regressions](test_surface.py) also check regularized collision. The complete native suite passed on Apple Silicon with Python 3.9 and NumPy 1.26. Each raw cycle here contains all its wall steps. A peak jump is the largest absolute first difference within the cycle. High-frequency RMS removes the mean and first ten Fourier harmonics of that cycle. This statistic includes physical variation, startup, imperfect periodicity and numerical noise. The `fz_rms` column is the RMS fluctuation around the cycle mean.

### Work, pressure and conservation

The [periodic budget check](results/surface/motion_budget.csv) translates a rectangular body through a $24\times19\times28$ periodic box for 80 steps. The reference density is 3.4 kg/m³, spacing 0.03 m and time step 0.001 s. Body and fluid at rest give exactly zero force at each vertex. For a uniform translation at lattice velocity $(0.01,0.005,0.015)$, 24 cells are covered and 24 exposed. The largest absolute nodal force component at zero gauge pressure was $2.45\times10^{-14}$ N. At uniform density ratio 1.015 the intended pressure was 15.3 Pa. The largest component error against the integrated triangle pressure load was $1.56\times10^{-14}$ N.

A second translation uses lattice velocity $(0.03,0.01,-0.03)$, spatially varying density and velocity, 88 covers and 64 exposures. The largest provisional mass error was $2.30\times10^{-7}$ kg. The largest departure of corrected mass from its initial value was $3.33\times10^{-15}$ kg. The one-step momentum identity including transport held to $1.51\times10^{-14}$ N s. The maximum absolute difference in endpoint work was $7.63\times10^{-21}$ J.

The tests also expand a closed box, force the short-link fallback in a narrow gap, and compare a 0.17-cell-thick plate with an independent NumPy ray and population calculation. The plate lies entirely between two lattice rows. The check compares both intercepted directions, field values, net force and the mass correction. A restart saved during a pending geometry change reproduces the accepted geometry and the next reaction exactly on the same build.

### Tangential shear in circular Couette flow

The inner radius is 1 m and outer radius 2 m, with a stationary outer shell of thickness 0.5 m. Both cylinders use a single periodic span of length $h$. The fluid has $\rho=1$ kg/m³ and $\nu=0.1$ m²/s. The inner polygon is fixed and prescribed material velocity is tangential, with $\Omega=0.1$ rad/s in the x,z plane. Positive torque here is $x F_z-z F_x$. In the annulus,

$$
u_\theta=Ar+B/r,\qquad A=-\Omega/3,\qquad B=4\Omega/3,\qquad
T_{\rm inner}=-4\pi\rho\nu B h .
$$

Start with this velocity and its centrifugal pressure gradient. The outer fluid starts at rest. With $N$ intervals across the gap choose $h=1/N$ m and $\Delta t=1/N^2$ s. Disable subgrid viscosity. Sample the velocity at 10 s, one gap diffusion time. Average torque over the final quarter of this run. [Couette measurements](results/surface/couette.csv)

| Intervals | Relative velocity L2 error | Relative inner torque error | Work / exact work |
| ---: | ---: | ---: | ---: |
| 4 | 1.547% | −0.287% | 0.997134 |
| 8 | 0.365% | −0.0653% | 0.999347 |
| 16 | 0.0689% | −0.00221% | 0.999978 |

### Oscillating cylinder and added mass

A cylinder moving through initially quiescent fluid tests pressure loading, shear and frequent cell changes together. Use $D=1$ m, $\rho=1$ kg/m³, peak speed $U=1$ m/s, period $T=5$ s and $\nu=0.01$ m²/s. Thus $Re=100$ and the Keulegan–Carpenter number $UT/D=5$. Start at the negative displacement extremum with zero speed, using $z(t)=-(UT/2\pi)\cos(2\pi t/T)$. The benchmark family is described by [Dütsch et al.](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/lowreynoldsnumber-flow-around-an-oscillating-circular-cylinder-at-low-keulegancarpenter-numbers/4FA2C65919CD7E90E9C9FA3D2076AF47)

Use the 25D by 20D domain and approximate Mach 0.05 of [Abalakin, Zhdanova and Kozubskaya, section 3.1](https://congress.cimne.com/eccm_ecfd2018/admin/files/filePaper/p1797.pdf#page=5). The present x range is $[-10D,15D]$. The left velocity is zero and the right exit uses radiation. The z direction spans $[-10D,10D]$ with a half-cell offset and periodic wrapping. The y span is one cell $h=D/N$, so spanwise modes are absent. The cylinder has $12N$ sides. Use $\operatorname{round}(100\sqrt{3}N)$ steps per cycle, molecular viscosity alone, and five cycles. The initial phase, boundary implementation, lattice spacing and numerical method differ from the reference.

Fit the raw force over each cycle by ordinary least squares. With $v=\dot z/U$ and $a=D\ddot z/U^2$ use

$$
f=\frac{F_z}{\rho U^2D h}
=-\tfrac12 C_D v|v|-\tfrac{\pi}{4}C_A a .
$$

The comparison is with the **numerical** fine-grid coefficients $C_D=2.043$, $C_A=1.433$ in [Abalakin et al., Eq. 6 and Table 1](https://congress.cimne.com/eccm_ecfd2018/admin/files/filePaper/p1797.pdf#page=6). The two-term fit omits other force components and higher harmonics. Its residual measures the quality of this reduced description. The table uses the fifth cycle. [All cycles](results/surface/oscillating.csv) and [unfiltered fifth-cycle samples](results/surface/oscillating_last.csv)

| Intervals per D | $C_D$ | Difference | $C_A$ | Difference | Peak jump in $f$ | High-frequency RMS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 2.0118 | −1.53% | 1.6919 | +18.07% | 0.38687 | 0.16847 |
| 12 | 1.9694 | −3.60% | 1.5768 | +10.04% | 0.20468 | 0.08180 |
| 16 | 1.9745 | −3.35% | 1.5259 | +6.48% | 0.15340 | 0.06017 |
| 24 | 1.9930 | −2.45% | 1.4866 | +3.74% | 0.07971 | 0.02263 |
| 32 | 2.0034 | −1.94% | 1.4738 | +2.85% | 0.02600 | 0.00970 |

At 32 intervals per diameter, there were 3,156 covers and 3,156 exposures in one cycle. The principal force harmonic had amplitude 1.69765. From cycle four to five, $C_D$ changed by 0.05% and $C_A$ by 0.19%. Both coefficients are within 3% of this numerical reference on the finest grid. The coarse-grid drag error is nonmonotone. The 8-cell result illustrates that agreement in drag can coexist with a large added-mass error.

![Circular Couette shear, cylinder load comparison and force variations](results/surface/loads.svg)

### Fixed wall at low viscosity

On a homogeneous span plane, spanwise velocity in the linear limit is a passive component. A pressure wave or in-plane gust cannot physically supply a spanwise pressure gradient here. A growing spanwise perturbation is therefore a useful numerical warning.

Use the [scaled sharp-edge NACA 0012 definition](https://tmbwg.github.io/turbmodels/naca0012_val.html), clipped to $0.0005\le x/c\le0.997$ before rotation. The section has 65 cosine-spaced stations on each side and 14° incidence. The 0.08 m chord uses 16 intervals. On a $145\times1\times80$ grid, take $h=0.005$ m, $\Delta t=40$ µs, $\rho=1.2$ kg/m³ and $\nu=1.5\times10^{-5}$ m²/s. This gives $Re=40{,}000$ and $\tau_0=0.500072$. The 7.5 m/s inlet and 0.3 m/s, 37.5 Hz z gust ramp up over 800 steps. Use the radiation outlet, recursive collision and Smagorinsky coefficient 0.16.

Start from rest with zero-mean Gaussian y perturbations of standard deviation $10^{-6}$ m/s, seed 3942. Their measured peak was $4.64\times10^{-6}$ m/s. After 8,000 steps the [time-interpolated wall](results/surface/transverse.csv) had peak $5.99\times10^{-9}$ m/s. With only the temporal blend of persistent cuts disabled, the [spatial-only control](results/surface/spatial_only.csv) reached 0.0932 m/s. This tests a specific wall instability. Three-dimensional disturbances, other incidence angles and local separation still require independent checks.

### Prescribed heave of a finite wing

Use the same scaled NACA 0012 profile and trim at 5° incidence, rotated about quarter chord. The 0.08 m chord and 0.16 m span define the reference area. A clipped, capped, cosine-spaced mesh with 12 chordwise, 20 spanwise and 6 thickness intervals gives 866 vertices and 1,728 triangles. The Cartesian domain has $97\times64\times48$ sites with origin $(-0.12,-0.0775,-0.1175)$ m. Use the same spacing, time step, density, viscosity and SGS model as the fixed section.

Prescribe $z=-0.65h\cos(2\pi t/T)$ with $T=666\Delta t$, about 37.54 Hz. Initialize at rest. The first test has still fluid and three cycles. The second ramps the inlet to 7.5 m/s over 800 steps and runs four cycles. Both use a radiation outlet with zero gust. Normalize lift by the same force $0.5\rho(7.5)^2(0.08)(0.16)=0.432$ N. That scale allows direct comparison even in still fluid.

| Last cycle | Lift harmonic amplitude | High-frequency RMS | Peak jump | Work by fluid per cycle |
| --- | ---: | ---: | ---: | ---: |
| Still fluid | 0.37845 | 0.01306 | 0.04366 | −0.251 mJ |
| Flow at 7.5 m/s | 0.29718 | 0.03280 | 0.10865 | −0.759 mJ |

Each cycle covers 1,344 sites and exposes 1,344 sites. Up to 64 change in a single direction at once. The largest jump in the final moving-air cycle is about 37% of the principal lift amplitude. The wing is highly under-resolved, with fewer than two intervals across its maximum thickness. The case is a numerical motion check, without a measured lift reference. It does not establish high-Reynolds-number load fidelity or flutter. [Cycle summaries](results/surface/heave.csv) and [last-cycle samples](results/surface/heave_last.csv)

![Raw lift and changes at geometry transitions on the finite wing](results/surface/heave.svg)

The [transition control](results/surface/transition.csv) limits blending to links whose two endpoints stay fluid across the transition. The current algorithm includes a neighboring site that becomes solid or fluid during the step. For the oscillating cylinder at 12 intervals per diameter, the peak jump fell from 0.54517 to 0.20468. The fitted drag and added-mass coefficients changed by less than 0.1% each. In the moving-air wing run, the peak jump fell from 0.22032 to 0.10865 and the principal lift amplitude changed from 0.29715 to 0.29718. In still fluid the peak jump changed little, from 0.04368 to 0.04366. The method reduces some abrupt changes while preserving a substantial residual.

For a coupled study, plot forces against `covered_sites`, `uncovered_sites` and the link count. Check a static control, perturb the grid offset and repeat with finer space and time resolution. Compare phase, damping, integrated work and the structural spectrum, including a free response after any imposed forcing ends. Treat a response that changes with cell crossings or grid placement as unresolved. Do not cut material from a structural model solely because a face received few link hits.

## Reproduction

Run the following in the repository root with C++20, Python 3.9+, NumPy and Matplotlib 3.6+. Keep the cases sequential. Use a fresh output directory for each sweep.

```sh
make check-les PYTHON=python
make -C les surface PYTHON=python THREADS=1 OUT=../runs/sharp
```

The larger cylinder run used about 214 MB maximum resident memory and six minutes on one Apple Silicon worker. The `surface` target generates `runs/sharp/surface/report`. For a single motion case with a separate output path, run `python les/surface_study.py cylinder --cells 12 --out runs/short`. Available cases are `analytic`, `transverse`, `cylinder`, `still` and `heave`. The `report` action reads the full sweep, recomputes last-cycle statistics from the saved raw data and writes CSV tables and SVG plots.

To reproduce both controls, apply [the transition change](transition_control.patch) and [the spatial-only change](spatial_control.patch) to two **separate disposable source copies**. The main library and source remain unchanged. The following block uses a POSIX shell, `patch` and the completed one-thread sweep above.

```sh
set -e
scratch=$(mktemp -d "$PWD/runs/sharp-control.XXXXXX")
for variant in transition spatial
do
    dst="$scratch/$variant"
    mkdir -p "$dst/les" "$dst/solver/physics" "$dst/solver/core"
    cp les/Makefile les/*.h les/*.cpp les/*.py les/*.csv "$dst/les/"
    cp solver/physics/types.h "$dst/solver/physics/"
    cp solver/core/parallel.h "$dst/solver/core/"
    (cd "$dst" && patch -p1) < "les/${variant}_control.patch"
    make -C "$dst/les"
done
control="$scratch/data"
python "$scratch/spatial/les/surface_study.py" transverse --out "$control"
python "$scratch/transition/les/surface_study.py" cylinder --cells 12 --out "$control"
python "$scratch/transition/les/surface_study.py" still --out "$control"
python "$scratch/transition/les/surface_study.py" heave --out "$control"
python les/surface_study.py report --out runs/sharp/surface --control "$control"
```

The second report, `runs/sharp/surface/report_control`, includes both control comparisons. The saved [results](results/surface) use these paired runs. Native and NumPy reduction order can affect the last digits. The two patched libraries are controls for diagnosis and should stay separate from coupled runs.
