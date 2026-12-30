# A single fixed 2:1 refinement box

This experimental option puts the whole moving wall and a chosen part of its wake on a uniform fine lattice. The exterior uses twice the spacing and twice the time step. The motion and reaction are still evaluated on every fine step. It is intended for low-Mach, Cartesian calculations. Domain and turbulence-model sensitivity remain part of verification for each application.

**Main finding.** In one prescribed heave test, switching from uniform fine to a refined box changed the lift history by 2.46% in relative L2 and the net work by 0.20% of absolute work. The moving-wall timing saved 39% of CPU time. **One comparison goal was missed.** Coarse oblique-wave pressure differed by 10.086% against a 10% goal. A thin wake or a gust crossing the interface also reveals errors invisible in the net force. Review the [measured comparisons](#measured-comparisons) before using the method in a stability calculation.

## Reproduction and assessment plan

Use a C++20 compiler, Python with NumPy and, for the study plots, Matplotlib. From the ASTRA root use a fresh output directory.

```sh
make -C les check-refinement PYTHON=python3
make -C les refinement PYTHON=python3 THREADS=1 OUT="$PWD/runs/box"
```

The second target runs the paired studies and writes `runs/box/refinement/report`. To schedule a single case, for example, run `python3 les/refinement_study.py heave --grid refined --threads 1 --out runs/box/refinement`. Each case creates a fresh child directory and records the SHA-256 hashes of the solver and study files. To render again from complete data, run `python3 les/refinement_study.py report --out runs/box/refinement` and `python3 les/refinement_symbol.py --out runs/box/refinement`. The report checks build consistency and the prescribed motion, wall occupancy, and signed work. The numerical control uses the same collision, exterior boundary and physical time interval on the equivalent uniform fine grid. All amplitudes, phases, loads and work use the unfiltered histories.

Three supplemental runs read options and check hashes from the existing heave or gust comparisons. Run them with the same build to reproduce the timing and spanwise symmetry controls.

```sh
python3 les/refinement_cost.py --out runs/box/refinement
python3 les/refinement_symmetry.py --out runs/box/refinement
python3 les/refinement_symmetry.py --full-span --out runs/box/refinement
```

The following engineering goals were chosen after exploratory one-dimensional pulse and two-dimensional vortex diagnostics, before the first paired-resolution study and moving-wing comparison. We retained them when revising the synchronization to reduce a two-step forcing artifact. They compare two numerical models. They provide no experimental tolerance.

- On the specified Gaussian pulse, look for a reflected characteristic below 1% of the incident amplitude and transmitted peak within 1% of the uniform-fine value in both directions.
- Check decay and phase of advected sinusoidal shear against the analytic solution with the SGS model disabled. The goal is less than 2% field error at the finer setting. Compare the SGS response separately where each grid's physical filter width matters.
- For the smooth vortex at the coarser setting, compare velocity and pressure perturbations with uniform fine using relative spatial L2 targets of 5% and 15%. Require a reduction at the next resolution. For oblique sound crossing corners, aim for less than 10% pressure discrepancy at the coarser setting and a reduction on refinement.
- In closed periodic tests, target mass drift below `1e-11` of initial mass and net impulse residual below `1e-11` of mass times lattice speed at synchronized times. Measure both from a composite quadrature.
- For prescribed 3D heave, compare the unfiltered lift trace and signed net work on the final complete period after startup. Target less than 5% relative L2 lift error and less than 5% work difference normalized by the sum of absolute uniform-fine step work. Report occupancy changes and phase. A small error relative to the uniform-grid calculation says nothing about convergence to a physical flutter boundary.
- Measure setup and transient cost separately and use identical worker counts and sampling for matched timings.

## API and boundaries

Use `from refined_les import RefinedFlow`. All ordinary `Flow` arguments use the equivalent uniform **fine** lattice in SI. Add one keyword-only `fine_box` with two inclusive triplets of global fine site indices. The class has its own checkpoint format. Existing `Flow` callers do not opt in by building the new module.

```python
from refined_les import RefinedFlow

with RefinedFlow(shape=(145, 96, 80), fine_box=((28, 16, 26), (80, 80, 54)),
                 dx=.005, dt=.00004, rho=1.2, nu=.0006, velocity=(7.5, 0., 0.),
                 origin=(-.2, -.1375, -.1975), cs=0., boundary="radiation",
                 collision="recursive", ramp_steps=800, threads=1) as flow:
    # For sharp walls attach the surface before any time step, then use
    # flow.trial_surface(points_m, velocities_m_s) for each coupling trial.
    flow.trial()                 # alternatively pass marker positions, speeds and areas
    flow.commit()                # one accepted fine time step
    sample = flow.probes([[44, 48, 44]])
```

- The inlet/outlet domain has odd `nx`, retaining both physical end sites. Use `open` or `radiation`. Fully periodic domains have even `nx`. The other periodic extents are even, with `ny=1` allowed for an extruded section. Each coarse grid needs at least four sites in x and z. A channel's half-spacing walls require a separate treatment and are excluded here.
- For each cut axis the lower and upper indices are even, at least 12 fine intervals apart and at least four fine intervals from the global ends. A periodic axis may instead occupy the entire axis from 0 to `n-1`. At least one axis must be cut. Inlet and outlet stay on the exterior grid. The coordinates of site zero, acoustic speed, physical viscosity and mean velocity are shared by both grids. Gust frequency must be below the **coarse** Nyquist limit.
- Supply every sharp skin vertex or diffuse marker within the box, at least **10 fine intervals** from all cut faces throughout the motion. This buffer isolates wall operations from the correction and interpolation stencils. It does not ensure wake resolution. Place the faces beyond the probes and the energetic part of the near wake, then repeat with more clearance. Existing geometry, orientation and motion limits in [SURFACE.md](SURFACE.md) also apply. An immersed body can never be divided across the grids.
- A sharp surface takes its initial reference density from the allocated fine grid outside occupied sites, just as a single grid uses its own fluid cells. Use a uniform initial pressure when comparing wall transport across different box extents. For a nonuniform initial density check `surface_reference_density` explicitly.
- `flow.fine_interior` gives the inclusive bounds of directly computed samples. `flow.fine_fields()` returns that region. `probes(indices)` and `fields(indices)` read only requested sites. `fields()` and `solid_mask()` materialize the full fine-equivalent domain. Exterior output is trilinear in density, momentum and physical SGS viscosity. At odd accepted times it also interpolates between the two bracketing coarse moments. For an imposed inlet, `inlet_velocity` remains the exact fine-time command. Odd-time exterior samples are estimates of the coarse solution. Probes never feed a trial.
- `extrema()` returns upper bounds for speed, absolute density departure in kg/m³ and SGS kinematic viscosity, including both overlap traces. The velocity bound follows from convexity after positive-density interpolation. `integrals()` gives composite trapezoidal mass, excess over nominal density, momentum and kinetic energy. With a sharp wall it excludes occupied lattice sites. For a changing voxel count include `surface_reference_density * (solid_sites * dx**3 - solid_volume)` in the mass comparison, and include the reported wall transport impulse in the momentum comparison.
- `interface_diagnostics()` returns the maximum and RMS differences in pressure and velocity on common nodes **before** trace projection at the latest synchronization, plus signed mass and impulse corrections to the fluid during that coarse interval. These corrections are inter-grid flux accounting. Adding them to the body load would double count a numerical transfer. A large preprojection discrepancy indicates an under-resolved interface even if the structural iteration converges.
- `RefinedFlow.grid_bytes(shape, boundary, fine_box=...)` estimates the two grids and interface storage. Add immersed-wall scratch, output arrays and checkpoint staging separately.

## One reversible FSI step

At a synchronized time $t$, both levels contain committed post-collision populations. A coarse prediction advances the exterior from $t$ to $t+2\Delta t$. It reads only old states, including a receiver layer four fine intervals inside each cut face. On both subintervals the fine stream and collision extend up to the common plane, two intervals inside each face. One layer immediately outside it supplies incoming populations. The outermost allocated row is dormant. The hidden coarse interior is skipped except for the receiver.

The [overlap algorithm in section 5.2](https://doi.org/10.1016/j.compfluid.2021.104970) provides useful context. Here both fine steps use the same spatial ghost reconstruction. At $t+\Delta t$, use the arithmetic mean of the two bracketing exterior densities and momenta, the conservative correction on the common nodes derived below, and the fine midpoint at the inner receiver. At $t+2\Delta t$, use the actual reconciled values on both levels. This keeps pressure and shear transfer active on every physical time step. The time interpolation remains a source of dispersive and dissipative error at high frequencies.

Only the fine lattice has immersed geometry. Both trial paths use the existing force, work, area and marker conventions at the new fine time. Repeated coupling iterations reuse both predictors and rebuild only the changed wall contribution. Corrections to the fine state reach at most seven fine intervals from a cut face. A trial that moves a body into the protected buffer fails and invalidates the candidate. No interpolation of forces in physical time or averaging of two different structural trials is involved.

`commit()` swaps the fine buffer on every accepted step and the exterior buffer only on the second. Both swaps occur in one nonthrowing native call. A pending second trial retains a copy of the unprojected common exterior predictor so even a failed trial cannot alter accepted midpoint observations. `rollback()` leaves accepted states, sharp-wall history and the first-half register in place. Version 4 checkpoints contain both accepted population arrays and sharp-wall data when present. At an odd accepted time they also contain the remaining coarse half flux, the first-half integrated correction and the common-node midpoint increments. `RefinedFlow.load(path, threads=...)` reconstructs the disposable forward estimate. A uniform checkpoint or earlier experimental version is rejected.

## Spatial transfer and physical scales

For $H=2h$ and $\Delta T=2\Delta t$, $h/\Delta t$ and the numerical acoustic speed $h/(\sqrt{3}\Delta t)$ are unchanged. Molecular shear time on each level is $\tau_0=1/2+3\nu\Delta t/h^2$ using that level's units. Thus $\tau_{0,c}-1/2=(\tau_{0,f}-1/2)/2$. This scaling also applies to the numerical trace damping. The uniform and fine operators retain $\tau_{b,f}=1$, while only the coarse instantiation uses $\tau_{b,c}=3/4$. The coarse contribution added to each diagonal post-collision stress is $-(\operatorname{tr}\Pi^{neq})/9$. The isotropic Hermite subtraction in the equilibrium base maintains the density. Independent shear and trace relaxation follows the [rotationally invariant split of Li and Shan](https://doi.org/10.1103/PhysRevE.103.043309).

The fine ghost layer obtains density and momentum by tensor cubic interpolation of active or restricted exterior moments. At each spatial midpoint the stencil is $(-1,9,9,-1)/16$, with derivative $(1,-27,27,-1)/48$ per **fine** interval. Aligned coordinates use injection and centered derivatives. Differentiate momentum using $\partial u=(\partial j-u\,\partial \rho)/\rho$. At coarse receiver nodes four fine intervals from a cut, copy the coincident density and momentum, then evaluate the centered velocity gradient with a $[1,2,1]/4$ transverse filter in each other direction. Scale the derivative to one coarse spacing. This follows the motivation for [filtered fine-to-coarse decimation](https://doi.org/10.1016/j.jcp.2012.03.015) and [strain scaling and interpolation at grid transitions](https://arxiv.org/abs/2004.11863).

For symmetric strain $S$, let $S'=S-\operatorname{tr}(S)I/3$. In target lattice units, the interpolated post-collision stress is

$$
\Pi^*=-\frac{2\rho}{3}\left[(\tau_0+3C_s^2\sqrt{2 S':S'}-1) S'
 +(\tau_b-1)\frac{\operatorname{tr}(S)}{3}I\right].
$$

Reconstruct the regularized populations, including the recursive mixed third moments when selected. The gradient formulation remains defined at $\tau_0=1$. The model width in physical units doubles on the outer grid, so the physical SGS viscosity of equally strained layers can differ by a factor of four. Transfer cannot restore unresolved vortices, hydrodynamic instability or turbulence lost in the coarse region.

## Composite conservation

The following local flux and trace corrections are specific to this implementation. [Guzik et al.](https://doi.org/10.1016/j.jcp.2013.11.037) explain why matching collocated states alone is insufficient for global conservation. [Astoul et al.](https://arxiv.org/abs/2004.14887) examine acoustic artifacts and direct coupling. Their methods provide context. The equations here define a separate nodal overlap operator.

Let $\chi$ equal one inside the common planes, zero outside, and one half for each coordinate exactly on a common plane. Multiply the factors at edges and corners. With $D=3$ or $D=2$ for a span-one section, the composite volume weights are $\chi_f$ and $2^D(1-\chi_c)$ in units of fine volume. Exterior x endpoints use half weights in the physical domain integral.

For a post-collision distribution define the contribution of streaming to a weighted sum of conserved moments as

$$
B(g,\chi)=\sum_{x,q}[\chi(x+e_q)-\chi(x)]\,(1,e_q)\,g_q(x).
$$

Over two fine times the interface correction required is $2^D B_c-B_f(t)-B_f(t+\Delta t)$. Inlet, outlet and wall sources remain separate. On D3Q19 a diagonal link changes at most two factors of $\chi$. The exact identity $\Delta(ab)=\bar a\,\Delta b+\bar b\,\Delta a$ partitions its contribution between incident faces, including edge and corner cases. The normal link flux is averaged over the two intervals adjoining the shared plane and diagonal fluxes are split over their two tangential endpoints.

On each face use bilinear prolongation $P$ and its trapezoid-weighted transpose $R$. The coarse comparison uses $RP$ on the coarse flux and $R$ on each fine flux. This gives the same weights to an affine tangential variation on both levels. Apply half of the integrated coarse flux less the actual integrated fine flux on **each** subinterval. A tangential binomial filter of the residual with reflected endpoints preserves its integral. Spread the correction by $P$ and a four-site normal strip smoothed with $[1,2,1]/4$. Its six weights are $(2,3,4,4,3,1)/8$, giving integral two with half weight on the first plane. This redistributes the local discrepancy across a narrow strip while preserving the integrated correction on each face.

For matching the common density and momentum, use a single bilinear mapping $P$ over all shared sites, counting each edge or corner once. Let $w^f,w^c$ denote the composite weights above. Define the nodal fraction

$$
a_j=\frac{\sum_i w^f_i P_{ij}}{w^c_j+\sum_i w^f_i P_{ij}}.
$$

At the midpoint, let $d_*=(m_c^n+\widehat m_c^{n+2})/2-m_f^{n+1}$ after the flux correction, using coincident values. Store $p=(1-a)d_*$. Add $Pp$ to the fine state. The equal and opposite weighted correction $-a d_*$ belongs to the interpolated exterior midpoint. It enters the midpoint observations and ghost construction, leaving the actual coarse predictor untouched.

At the endpoint let $d=\widehat m_c^{n+2}-m_f^{n+2}$ after the second flux correction. Apply

$$
\delta m_c=-a(d+p),\qquad \delta m_f=P[(1-a)d-ap].
$$

At coincident sites the endpoint difference becomes zero. Summing both fine increments gives $P[(1-a)(d+p)]$, whose weighted sum cancels that of the coarse increment by the definition of $a$. All increments use an exact equilibrium difference, preserving the local non-equilibrium second moment and updating recursive terms. Mass and linear momentum close to roundoff in the periodic composite budget at both substeps, subject to the wall terms described above. There is no exact kinetic-energy or angular-momentum constraint.

## What the controls measure

The smooth periodic cases use unit reference density and $h/\Delta t=1$ m/s. The two resolutions have $h=1$ and $0.5$ m. They are scaled numerical controls. Each pair starts from the same continuous equilibrium data, sampled independently at coincident sites. We compare whole fields on the equivalent fine lattice at a common physical time. For velocity, subtract the imposed uniform translation before forming the relative spatial L2 norm. For pressure, use gauge pressure relative to the reference density. The whole-field discrepancy includes the interpolation used for plotting and external probes.

- **Pulse.** Convect a Gaussian density perturbation of amplitude $10^{-4}$ and standard deviation 10 m to the right on a stream of 0.06 m/s. Initialize $u_x=U+c_s\log(\rho/\rho_0)$. For the two directions through the interface, record $u_x-U\pm c_s\log(\rho/\rho_0)$ at a source and a transmission probe. Subtract the backward component of the uniform solution in the window $118<t<261$ s, then normalize the maximum absolute deviation by the forward incident peak. Both absolute backward components remain in the case file. The delay uses the centroid of the squared transmission signal.
- **Shear and SGS.** Advect a transverse sine at 0.0625 m/s for 1,024 s. For constant $\nu=0.02$ m²/s compare to $0.005\exp(-\nu k^2t)\sin(k(x-Ut))$, $k=\pi/64$ m⁻¹. With $\nu=0.002$ m²/s and $C_s=0.16$, compare the recorded SGS viscosity against $(C_s h)^2|\partial_x u_z|$ from the centered velocity difference on each level away from the interface. This checks consistency with the implemented model. It cannot establish the accuracy of the model for turbulent flow.
- **Vortex.** Convect a vortex with 7 m radius from $x=58$ m to about $x=130$ m across the downstream interface. With $X,Z$ measured from its center in radius units, set $b=0.01\exp[-(X^2+Z^2)/2]$, $u=(0.06-Zb,0,Xb)$ and $\rho=\exp(-1.5b^2)$. The pressure gradient balances centripetal acceleration initially. Compare velocity and pressure at 1,200 s.
- **Oblique sound.** Propagate a small right-traveling isothermal wave with wave vector $2\pi(1/56,1/40,1/40)$ m⁻¹ through every face, edge and corner type for 120 s. A separate Fourier control in [refinement_symbol.py](refinement_symbol.py) advances the linearized 19 populations on a homogeneous grid. It uses the exact streaming phase, trace and shear relaxation, and six mixed third moments. The all-coarse estimate uses the outer operator everywhere. It includes the parity-dependent cosine factors for trilinear resampling. This estimates the dispersive error possible **without** any grid transition.
- **Thin wake.** A parallel Gaussian deficit has no pressure gradient in the incompressible continuum. It intersects both upstream and downstream interfaces. At 320 s compare gauge pressure with uniform fine in units of $\rho_0 U^2/2$. Vary Gaussian width and transverse offset to expose under-resolution. The deficit amplitude is 0.025 m/s on a 0.06 m/s stream. Molecular viscosity is 0.00096 m²/s and SGS is off.
- **Low-viscosity stability.** Check random perturbations at rest, in axial translation and with three translating components. These 2,000-step periodic runs have $\tau_f=0.500060$, $\tau_c=0.500030$ before SGS. Budget comparisons use unadjusted composite sums. Each separately recorded value of the net impulse error is normalized by the initial mass times lattice speed, except in the noise runs where the instantaneous mass is used.

The air controls use $U=7.5$ m/s, $c=0.08$ m, $\rho=1.2$ kg/m³, $\nu=1.5\times10^{-5}$ m²/s, $C_s=0.16$, recursive collision, and $U\Delta t/h=0.06$. This gives $Re_c=40\,000$ and numerical Mach $0.104$. It models the low-Mach equations with an artificial acoustic speed of about 72.17 m/s. Sound travel times differ from those in atmospheric air. At 16 intervals per chord $\Delta t=40$ µs with $\tau_f=0.500072$ and $\tau_c=0.500036$ before SGS.

The empty duct uses a 37.5 Hz sinusoidal 0.30 m/s transverse gust for 12 periods including startup. Fit the last six periods by ordinary least squares with sine, cosine and DC components. Compare the complex response of the refined and uniform calculations at the same physical stations. Inspect residual frequencies at or above 150 Hz and the nominally unforced spanwise velocity for numerical contamination. The independent duct control solves in frequency space for the transverse momentum $m$ and $H=\sum_q e_{qx}e_{qz}g_q$ on a uniform lattice. In the linearized recursive closure $\sum_q e_{qx}^2e_{qz}g_q=(1/3-U_l^2)m+2U_l H$, where $U_l$ is lattice speed of the background flow. The inlet imposes unit transverse amplitude with extrapolated nonequilibrium stress. The radiation outlet convects the transverse mode. Running the symbol with $h$ and $2h$ isolates the inlet and outer-grid response in the absence of the box.

For the independent force comparison use the capped NACA 0012 geometry at 5° incidence in [surface_study.py](surface_study.py), with 0.16 m span and 0.08 m nominal chord. The skin extends from $x/c=0.0005$ to $0.997$ in local airfoil coordinates. Prescribe heave of amplitude 3.25 mm and period 666 fine steps. The gust and heave frequencies differ slightly. The run covers three periods including the inlet ramp of 800 steps. Compare the last 666 samples directly by step index, without shifting phase or suppressing wall-site changes. The force scale is $\rho U^2 c\,b/2$ where $b=0.16$ m. The work check uses $\Delta t\,F_z v_z$ on every step. This is a transient motion test with a prescribed velocity. There is no structural model or feedback loop in this control.

## Measured comparisons

The [report](results/refinement/report/summary.json) retains the comparison goals, full precision and source hashes. The [individual runs](results/refinement/) include options, diagnostics and selected histories. The plot uses 1× for the base resolution and 2× for the halved spacing. The shaded interval in C is the directly sampled base-resolution fine region. The two colors in D and F distinguish the grid treatments at the same fine spacing.

![Matched pulse, fields, thin wake, prescribed heave lift and work](results/refinement/report/comparison.svg)

### Waves, vortex and shear

| Comparison | Base | Double resolution |
|---|---:|---:|
| Pulse reflected, fine to coarse | 0.1512% | 0.0401% |
| Pulse reflected, coarse to fine | 0.1238% | 0.0334% |
| Transmitted peak change, fine to coarse | +0.168% | +0.084% |
| Transmitted peak change, coarse to fine | −0.542% | −0.158% |
| Vortex velocity L2 | 3.700% | 0.814% |
| Vortex pressure L2 | 8.781% | 2.143% |
| Oblique wave velocity L2 | 9.705% | 2.151% |
| Oblique wave pressure L2 | **10.086%** | 2.238% |
| Sinusoidal shear L2 vs analytic, refined box | 0.1002% | 0.0243% |
| Sinusoidal shear L2 vs analytic, uniform fine | 0.0205% | 0.0049% |

At base resolution the oblique wave has about 12.6 exterior sites per wavelength. Its pressure error narrowly exceeds the 10% goal. We kept the goal unchanged. The [linearized uniform-grid control](results/refinement/report/sound_symbol.csv) reproduces the actual uniform-fine pressure histories to 0.035% in L2 or better. It predicts 10.55% and 2.59% relative pressure errors for **entirely coarse** propagation, with phase shifts of 5.81° and 1.41°. This supports exterior dispersion as a major contributor. It cannot separate incident, interpolated and scattered pressure point by point. For scale, at 16 intervals per chord in the air test, a wave at rest in the fluid has about 192 exterior sites per wavelength at 37.5 Hz but only 14.4 at 500 Hz. Monitor higher modes separately.

The Gaussian wake of 1.5 m standard deviation produces peak pressure discrepancies of **5.07% to 6.18% of dynamic pressure** across three offsets, falling to 1.80% to 1.92% when resolution doubles. At a half-meter offset, velocity-deficit L2 differences fall from 14.58% to 3.53%. Widening the Gaussian to 6 m at that offset reduces the base pressure discrepancy to 0.69%. A narrow wake exiting the fine domain can produce a false pressure source. Extend the box, check probes on both sides, and repeat at higher resolution.

The largest sampled relative closed-domain mass and impulse residuals were $5.80\times10^{-14}$ and $2.08\times10^{-14}$ or less. At the end of the three random-perturbation runs the maximum component deviations fell from $4.12\times10^{-5}$ m/s to between $4.97\times10^{-6}$ and $8.29\times10^{-6}$ m/s. These tests cover a finite duration and a small range of background velocities.

The SGS comparison illustrates a startup limitation. At 64 s, the SGS field differs from the local gradient estimate by 20.26% on the fine grid and 62.23% on the coarse grid at base resolution. Equilibrium initialization starts with zero nonequilibrium stress, and $|1-1/\tau|$ is near one. At 1,024 s those discrepancies drop to 0.060% and 0.249%, and the corresponding double-resolution values are 0.016% and 0.061%. The late agreement checks the local constitutive relation away from the cuts. The physical filter width still changes abruptly.

### Inlet and nonperiodic boundaries

The amplitude and phase columns compare the complex vertical velocity at $x/c=1.5$ from the inlet. The final column is the largest RMS pressure **difference** among probes at $x/c=0.5,1.5,2.5,5$. The thin duct spans the full periodic y and z axes. The 3D duct cuts all three axes.

| Outlet and section | Intervals per chord | Amplitude change | Phase change | Max RMS Δp (Pa) |
|---|---:|---:|---:|---:|
| Radiation, thin | 16 | −3.855% | +0.250° | 0.000902 |
| Radiation, thin | 32 | −1.012% | +0.029° | 0.000446 |
| Radiation, thin | 64 | −0.256% | +0.004° | 0.000222 |
| Radiation, 3D | 16 | −3.728% | +0.014° | 0.01055 |
| Open, thin | 16 | −3.804% | +0.260° | **9.496** |

The six-chord duct has a nominal zero-mean-flow quarter-wave frequency of 37.59 Hz, close to the 37.5 Hz gust. The open outlet imposes a fixed density. Its large pressure differences are consistent with sensitivity to reflections in this setting. Use the radiation option and check domain length for periodic excitation.

At 16 intervals per chord the [independent harmonic solve](results/refinement/report/gust_symbol.csv) gives 0.296496 m/s for uniform fine at $x/c=1.5$ against 0.296472 m/s measured. It predicts a 3.297% amplitude drop for a homogeneous coarse duct, accounting for much of the 3.855% drop with a box. The choice of inlet spacing affects the forcing seen by the wing. Report raw lift and motion, and compare complex ratios to a measured local incident gust separately. In a body run, the upstream probe may itself contain part of the response.

In the 3D duct the nominally zero spanwise velocity reaches 0.001154 m/s across the four probes during the final six cycles. In the [unseeded span survey](results/refinement/symmetry-local/cycles.csv) at $x/c=1.5$, across all 24 y positions, the local box produces an antisymmetric crossflow peaking near 0.000447 m/s in the final cycles. Reflection error stays below $8.3\times10^{-14}$ m/s even though the vertical gust amplitude varies across the span by 0.695% of the command. [Extending the same box through the periodic span](results/refinement/symmetry-span/cycles.csv) lowers the crossflow below $4\times10^{-14}$ m/s in those cycles. This identifies a small numerical transverse response from the cut faces. The two station amplitudes still differ from uniform fine by about 3.7%.

### Prescribed motion, work and cost

The equivalent fine domain has 97 × 64 × 48 sites. The inclusive fine box runs from `(12,4,10)` to `(66,58,38)`. During the last period the [uniform](results/refinement/heave-uniform/heave.csv) and [refined](results/refinement/heave-refined/heave.csv) runs each cover 1,344 sites and expose 1,344. Lift and drag histories differ by **2.455%** and **0.642%** in relative L2. The lift fundamental changes by +0.728% in amplitude and +0.699° in phase. The largest absolute lift coefficient change is 0.01750. Signed work on the wing is −0.92947 mJ for uniform fine and −0.92720 mJ with the box. The difference is **0.203%** of the 1.12305 mJ of absolute uniform work.

At the last synchronization the unprojected common pressure discrepancy reaches 12.60 Pa with 1.245 Pa RMS. The corresponding velocity values are 0.150 and 0.0158 m/s. On the last period, the even-minus-odd mean of the lift-coefficient difference is −0.000227. The L2 norm of its components at $f\Delta t\ge0.4$ is 0.070% of the full uniform lift norm. An alternating signal can include both wall-site changes and the two-step fluid transfer. Treat pressure spectra and small net damping estimates with care even when the prescribed motion comparison passes.

The [timing control](results/refinement/cost/summary.json) alternated box, uniform, uniform, box on one CPU worker under shared load. Each step first tried 90% of the commanded velocity, then the actual velocity before commit. All 120 accepted forces per run agreed exactly with the single-trial histories. Setup took 14–17 ms with the box and 32–39 ms for uniform fine. Excluding eight warmup steps, mean CPU time per step was 16.80 vs 27.46 ms, and elapsed time was 27.07 vs 54.23 ms. Estimated grid arrays took 44.2 vs 96.8 MB, excluding surface, process and output storage. Speedup depends on the box fraction, wake extent, wall cost, number of trials and worker count. The full 1,998-step single-trial runs took 55.0 and 97.6 s of elapsed time respectively.

These comparisons test the cost and error introduced by grid transfer. Both solutions share a coarse airfoil geometry, the same unresolved wall physics and the same numerical speed of sound. Agreement on these controls does not establish a physical flutter onset or a grid-independent turbulence prediction.
