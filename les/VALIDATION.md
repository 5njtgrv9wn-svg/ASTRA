# ASTRA LES verification

Measured on an Apple M6, macOS 27.2.1, Apple clang 21.0.0, Python 3.9.6 and NumPy 1.26.4. The CPU engine uses double precision. These tests cover the new physical-time path. The existing steady aircraft calculations have different governing models and grids.

The tables below use `collision="regularized"`. See [short-wave stability and recursive comparisons](STABILITY.md) for the optional collision rule, its limitations and a repeat of the analytical, outlet, Taylor–Green and large-domain wake studies. The [sharp-wall study](SURFACE.md#measured-results) separately evaluates shear torque, force and added mass of a translating cylinder, spanwise growth and prescribed heave on a finite wing.

## What the short tests exercise

`make check-les` passed 64 tests. The marker tests check the first four moments, interaction of two nearby markers as they cross the grid, restarts with all three kernels under WALE and recovery after rejecting a trial near the domain edge. A moving face within 3 × 10⁻¹⁰ lattice spacings of an integer plane exercises the [refill rule](SURFACE.md#refill-mass-and-momentum) in a one-plane section and a three-dimensional box with both collision rules. The checks cover co-moving equilibrium, zero net load, mask transitions, trial rollback and rejection of a separate unresolved gap. The lattice is checked against an independent NumPy implementation with a different direction order, full stress tensors and a fixed-point SGS update. The suite compares open and periodic cases with and without the closure and checks channel reflections, inlet profiles and wall clearances. The radiation boundary tests compare to a matrix form of characteristic flux splitting, check acoustic decay and verify recovery after a ramp. Additional checks cover a ramped inlet and gust cutoff, committed probes, recovery after a failed trial, identical repeated trials, restart on a different thread count, quadrature splitting, conservative force and torque transfer, and a periodic multi-step momentum balance with moving markers. See the [tests and numerical tolerances](test_les.py).

The [eleven WALE checks](test_wale.py) cover the SI tensor law, both collision rules, the cubic near-wall limit, thin and moving surfaces, rollback, restart and unsupported configurations. The [WALE study](WALE.md) compares oscillating shear, rotating walls and three-dimensional vortex decay.

The [eight sealed-volume tests](test_cavity.py) check pressure virtual work on opposite faces of a wall, cylinder decay, spherical acoustics, box compression, translation, rollback and restart, connectivity and invalid geometry. The [cavity study](CAVITY.md) gives the analytical derivations and refinement results. An additional 13 [two-level tests](test_refinement.py) run with `make -C les check-refinement`.

The [ten sharp-wall checks](test_surface.py) add an independent ray and population calculation for a plate thinner than one interval, pressure loads in a translating frame, a deformation test, conservation across changing occupancy, circular Couette flow, a low-viscosity disturbance, geometry limits and a restart during repeated geometry trials.

For recursive regularization, a separate 19 × 19 raw-moment solve gives reference populations for all four boundary types with SGS on and off. Tests also cover the stress after a wall impulse, restart with both old and new checkpoint metadata, small-amplitude periodic growth rates and gust convection in a domain without a wall. The [stability study](stability_study.py) compares both collision models with an independent Fourier analysis.

The Taylor–Green and cylinder studies preceded the addition of channel boundaries. The channel-enabled build reproduced the full 32³ Taylor–Green history and a 278-step, 16-interval cylinder pilot. The repeated histories matched at every recorded sample. Final cylinder velocities and pressures matched exactly at every site.

## Oblique shear wave

The periodic velocity perturbation has wave vector $k=2\pi(1,2,-1)$ and polarization along $(1,1,3)$. The dot product vanishes, so its exact solution is advection by the uniform mean and amplitude decay by $\exp(-\nu |k|^2 t)$. At $t=0.25$ with $\nu=0.02$ and $\Delta t=4/N^2$, the relative L2 velocity error fell by approximately four when the resolution doubled.

| Sites per axis | 16 | 24 | 32 | 48 |
| --- | ---: | ---: | ---: | ---: |
| Relative error | 8.18% | 3.70% | 2.10% | 0.94% |

[Full shear wave data](results/shear_wave.csv)

## Oscillating immersed sheet

An infinite sheet moves tangentially at $A\cos(\omega t)$, with $A=0.08$ m/s, frequency 1 Hz and a 1 m gap between periodic copies. The fluid has density 1.2 kg/m³ and kinematic viscosity $\pi/36$ m²/s. The exact Stokes solution for amplitude $U(z)$ and complex fluid reaction per area $F/S$ is

$$
q=(1+i)\sqrt{\omega/(2\nu)},\qquad
U(z)=A\,\frac{\cosh(q(z-1/2))}{\cosh(q/2)},\qquad
F/S=-2\rho\nu A q\,\tanh(q/2).
$$

Both faces contribute. The reference force amplitude is 0.141497 Pa. The last of three periods gives a complex Fourier coefficient for each measured velocity and the total force. The velocity column is the relative L2 error of the complex profile. The force column is the magnitude of the complex difference divided by the reference magnitude.

| Sites across gap | Velocity error | Force error | Amplitude in Pa | Phase error |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 41.06% | 48.48% | 0.19678 | 13.97° |
| 24 | 22.40% | 23.97% | 0.16723 | 8.24° |
| 48 | 11.57% | 11.92% | 0.15387 | 4.45° |
| 96 | 5.86% | 5.94% | 0.14756 | 2.31° |

**The original 24-site check missed its 15% target.** At that spacing the Stokes penetration depth spans only four sites. The short suite now retains the 12- and 24-site runs and extends the same criterion to 48 sites. It also requires both errors to decrease by at least 30% at each doubling. The observed force convergence is close to first order. Peak interpolated marker slip stayed below $4\times10^{-15}$ m/s throughout this test, despite the much larger force errors. Refining the fluid grid is essential even if a coupling iteration has converged.

[Full sheet data](results/sheet.csv) · [Analytical cases](analytic.py)

### Marker alignment

Repeat the same periodic sheet at normal displacements $0$, $h/4$ and $h/2$ from a lattice plane. Shift the analytical profile with the sheet and use the same spacing, step, motion, viscosity and one forcing pass. The following are relative **complex force errors** with the standard collision. [All offsets and velocity errors](results/marker_sheet.csv) · [Recursive collision](results/recursive/marker_sheet.csv)

| Sites across gap | Roma, aligned | Linear, aligned | Linear, ¼ cell | Roma or linear, ½ cell | Bao, aligned | Bao, ¼ cell | Bao, ½ cell |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 48.48% | 15.63% | 36.67% | 45.03% | 61.33% | 61.25% | 61.16% |
| 24 | 23.97% | 8.09% | 18.37% | 22.13% | 29.80% | 29.77% | 29.74% |
| 48 | 11.92% | 4.11% | 9.19% | 10.97% | 14.69% | 14.68% | 14.66% |
| 96 | 5.94% | 2.07% | 4.60% | 5.46% | 7.29% | 7.29% | 7.28% |

Linear aligned transfer reduced the force error at 24 sites to 8.09%. A quarter-cell shift took it back above the 15% target. The peak final slip over all sampled steps and offsets was below $5\times10^{-15}$ m/s. The same refinement trends hold with recursive collision. The difference between kernels depends on alignment, even though the [discrete force and power balances](METHOD.md#immersed-projection) hold for all three.

The wider five-point rule trades less sensitivity to grid position for larger force error on this sheet. At 24 sites its error spans just 0.06 percentage point across the three offsets, but all three errors exceed the target. For a separate local check, [the two-marker test](test_les.py) integrates a projected impulse across the transverse axes and calculates the overlap of the resulting weights with a copy translated by one site. Over 65 offsets in $[0,1/2]$, the range of that cross term in $JJ^\mathsf{T}$ falls from 0.02778 (Roma) to 0.00168 (Bao). This probes a single pair at uniform density. For moving boundaries measure the response across offsets and through actual grid crossings.

```sh
python les/analytic.py --marker-sweep --out runs/markers
python les/analytic.py --marker-sweep --collision recursive --out runs/markers-recursive
```

## Plane Poiseuille flow

The plane channel has height $H=1$ m, length $2H$, density 1.2 kg/m³ and kinematic viscosity 0.05 m²/s. The imposed inlet mean $U_m=0.05$ m/s gives $Re_H=1$. Pressure at the outlet is fixed to zero gauge. Starting from rest, the inlet ramps over two seconds. Half-way bounce back enforces the two stationary z walls. The reference solution is

$$
u_x=6 U_m (z/H)(1-z/H),\qquad
u_y=u_z=0,\qquad dp/dx=-12\rho\nu U_m/H^2=-0.036\ {\rm Pa/m}.
$$

The comparison uses all velocities over the central half of the channel. A linear fit to cross-sectionally averaged pressure there estimates the axial gradient. This checks both wall placement and the pressure loss required to sustain the inlet flow.

| Sites across height | Velocity error at 60 s | Slope in Pa/m at 60 s | Slope error at 60 s | Slope error at 20 s |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 0.5448% | −0.035971 | 0.0811% | 0.0325% |
| 24 | 0.1379% | −0.035992 | 0.0217% | 0.0245% |
| 48 | 0.0347% | −0.035998 | 0.0056% | 0.0054% |

**The original 20 s check missed its 35% pressure-error reduction target from 12 to 24 sites.** The coarse-grid pressure gradient crossed the exact value during startup. Its apparent accuracy at 20 s overstated the accuracy after settling. The extended calculation retains those measurements and compares the 40 s and 60 s results. The changes in the velocity field and pressure gradient, relative to the corresponding reference norms, are both below 0.00012% for all grids. At 60 s each doubling reduces the two errors by at least 73%. The short test now checks settling, retains the refinement target and requires less than 1% error at 24 sites.

[Channel measurements at 20, 40 and 60 s](results/channel.csv)

## Three-dimensional Taylor–Green vortex

The [Re = 1600 workshop case](https://how5.cenaero.be/sites/how5.cenaero.be/files/2025-01/BS1_TaylorGreenVortexRe1600_0.pdf) provides the initial velocity and pressure in a periodic cube of side $2\pi$. The reference length, density and speed are each one. ASTRA uses the isothermal equation of state to initialize the pressure perturbation and a fixed Smagorinsky coefficient $C_s=0.16$. This study follows the first ten convective times. It tests the combined effect of closure, grid, time step and numerical dissipation.

The [calculation](taylor_green.py) records $K=\langle \rho |u|^2\rangle/(2\rho_0)$ every 0.05. The dissipation estimate $\epsilon=-dK/dt$ uses centered differences inside the record and second-order one-sided differences at its ends. Energy also responds to pressure work in weakly compressible flow. The [reference dissipation](reference_tgv.csv) samples the black 768³ pseudo-spectral curve in [van Rees et al., Fig. 8](https://doi.org/10.1016/j.jcp.2010.11.031). The [reference energy](reference_energy.csv) is inferred from the same curve by

$$
K_{\rm ref}(t)=\frac18-\int_0^t\epsilon_{\rm ref}(s)\,ds.
$$

The [extraction script](reference_tgv.py) integrates each linear segment in the source drawing. It uses the overview to $t=7.5$ and the close-up thereafter. The [author's PDF](https://bpb-us-e1.wpmucdn.com/sites.mit.edu/dist/1/2096/files/2026/01/rees-2011.pdf) and an optional installation of pypdf suffice to regenerate either table. Drawing estimates from the two panels agree within $10^{-5}$ at the overlapping times. Their printed digits allow reproduction, with uncertainty from digitization.

| Grid | Steps | RMS error in $\epsilon$ | RMS error in $K$ | $K(10)$ | Final energy difference | Peak $\epsilon$ for $t>0$ | Peak time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32³ | 1,200 | 0.004547 | 0.025762 | 0.047829 | −35.78% | 0.01316 | 6.20 |
| 64³ | 2,200 | 0.002205 | 0.011966 | 0.060945 | −18.17% | 0.01135 | 8.45 |
| 128³ | 4,200 | 0.001047 | 0.004258 | 0.069840 | −6.23% | 0.01206 | 8.15 |
| Reference | | | | ≈0.074480 | | ≈0.01286 | ≈9.0 |

The RMS columns weight the 14 comparison points from $t=1$ to 10 equally. The three grids lose energy too early. Both RMS errors fall with refinement, but the peak time varies non-monotonically. The 128³ peak still occurs about 0.85 convective times early. Peak spatially averaged SGS viscosity falls from 0.001457 at 32³ to 0.000154 at 128³, compared with molecular viscosity 0.000625. Among recorded samples, peak local Mach reached 0.108 and the maximum absolute relative mass drift stayed below $1.6\times10^{-13}$. These observations characterize free decay. They leave near-wall turbulent stresses on a wing untested.

### Initial transient

The equilibrium initialization has zero non-equilibrium stress even though the initial strain is nonzero. The first differences include a strong transient. At $t=0$ the measured rates are 0.015215, 0.043274 and 0.010746 in increasing grid order. The initial incompressible molecular rate is $3\nu/4=0.00046875$. The 64³ rate even becomes negative at $t=0.1$ (−0.000747) as kinetic energy briefly rises. Sampling and the one-sided derivative make the initial estimate sensitive to this oscillation. The plot separates the first 0.5 units of time. The raw energy, derivative and comparison tables retain the startup values.

![Energy, startup transient and energy decay in three Taylor–Green runs](results/tgv.svg)

[Matched reference and simulation values](results/tgv_comparison.csv) · [All sampled observables](results/tgv_history.csv) · [Grid summaries](results/tgv_summary.csv)

## Periodic shedding behind a circular cylinder

The [wake case](cylinder.py) measures integrated forces on a fixed immersed surface at $Re_D=100$. With $D=1$ m, $U=1$ m/s, $\rho_0=1$ kg/m³ and $\nu=0.01$ m²/s the inflow Mach number is approximately 0.1. The calculation is laminar with SGS disabled. One periodic span plane enforces a homogeneous, two-dimensional solution. A small vortex in the initial streamfunction breaks symmetry. The inlet stays steady for all subsequent time levels.

The reference is the overset solution in [Aarnes et al., Table 1](https://arxiv.org/pdf/1806.06776#page=14). It uses a centered cylinder on a 50D × 50D domain with 24 Cartesian intervals per diameter, a separate body grid and characteristic open boundaries. Our smaller domain has 8D upstream and 16D downstream, with a transverse period of 16D. The larger run matches the reference box size and Cartesian spacing. ASTRA retains its immersed cylinder and velocity-inlet, pressure-outlet formulation in both domains.

Drag and lift coefficients divide the measured streamwise and vertical reactions by $\rho_0 U^2 D L_y/2$, with $L_y$ the actual periodic span. The averaging window starts at $tU/D=60$ and ends at 110. Complete cycles run between interpolated positive-going lift zero crossings. Mean drag, RMS lift and the crossing-based Strouhal number $St=fD/U$ use these cycles. An independent Hann-windowed spectrum uses the entire measurement window. Settlement requires five or more cycles, less than 5% coefficient of variation of their periods, less than 5% change in RMS lift between halves, and frequency agreement within 5%. This screen tests repeatability in time.

| Domain | Intervals per D | Cycles | Mean drag | RMS lift | $St$ | Spectral $St$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24D × 16D | 16 | 7 | 1.49595 | 0.26610 | 0.16602 | 0.16544 |
| 24D × 16D | 24 | 7 | 1.47439 | 0.26120 | 0.16842 | 0.16821 |
| 24D × 16D | 32 | 8 | 1.46445 | 0.25911 | 0.16955 | 0.16937 |
| 50D × 50D | 24 | 7 | 1.39584 | 0.24321 | 0.16203 | 0.16187 |
| 50D × 50D reference | 24 + body grid | | 1.347 | 0.234 | 0.166 | |

The three smaller-domain runs pass the time-history screen. Their mean drag and RMS lift decrease with refinement but at 32 intervals per diameter remain 8.72% and 10.73% high relative to the larger-domain reference. The smallest-grid Strouhal number differs from the reference by only 0.01% despite much larger load errors. Frequency agreement by itself is insufficient to establish accuracy for an FSI load calculation.

The **50D × 50D case** also passes the time-history screen. It gives **+3.63% mean drag, +3.94% RMS lift and −2.39% shedding frequency** relative to the overset solution. At identical spacing, moving the boundaries farther away and reducing transverse blockage from 6.25% to 2% changed the mean drag more than doubling the smaller-domain resolution. Both axial extent and transverse period changed, so this experiment cannot isolate their contributions.

In the larger domain, the window-mean RMS marker slip is 0.095% of the inflow speed, with a worst slip of 0.286%. All sampled outlet velocities remain positive in x during the measurement window. The mean inlet minus outlet mass flux is 0.029% of the nominal throughflow. This estimate uses plane-centered continuum fluxes and omits storage, so it cannot establish discrete mass balance. The periodic test measures mass and momentum conservation separately. The final maximum local Mach number is 0.134.

![Computed spanwise vorticity and lift coefficient for the 50D cylinder case](results/cylinder.svg)

[Wake summaries and checks](results/cylinder_summary.csv) · [Force histories sampled about every 0.1 convective time](results/cylinder_history.csv). The [report generator](validation_report.py) uses every solver time step to recompute the wake statistics before thinning the published histories.

## Radiation outlet

The [outlet study](outlet_study.py) compares the default fixed pressure with the optional [characteristic exit](METHOD.md#radiation-outlet). All cases use lattice units with unit spacing, time step and reference density. The sound speed is 1/√3. Viscosity is 0.002 except for the gust case, which uses 0.003. SGS is off. These are numerical boundary tests. Their results depend on pulse spectrum, incidence, dissipation, Mach number and probe placement.

For a normal pulse, a Gaussian density increment of peak 0.001 and standard deviation L/30 begins at L/4. The axial velocity perturbation is the sound speed times the natural logarithm of density. This excites the outgoing acoustic wave. A probe at 5L/8 measures pressure through 1.55 acoustic crossings. The reference is an otherwise identical 2L domain whose downstream boundary is too far away for an echo to return in that time. **Peak echo** divides the maximum absolute pressure difference from this longer run by the maximum incident reference pressure. It includes propagation loss on the return path. All nine cases are preserved in the [pulse table](results/outlet/pulse.csv).

| Length in intervals | Inlet Mach | Fixed pressure | Radiation |
| ---: | ---: | ---: | ---: |
| 96 | 0.0866 | 64.51% | 1.51% |
| 192 | 0.0866 | 75.04% | 1.25% |
| 384 | 0.0866 | 84.25% | 1.09% |

Across Mach 0, 0.0866 and 0.1559, peak echoes range from 59.36% to 86.94% at fixed pressure and from 1.01% to 1.67% with radiation. At fixed pressure the returning wave is inverted. Coarser pulses undergo greater numerical attenuation. The small remaining echo with radiation includes a slowly varying pressure offset.

![Normal pulse, outlet echo, quarter-wave pressure decay and startup from rest](results/outlet.svg)

The lower panels use 96 intervals, Mach 0.0866 and a probe at L/8. The initial quarter-wave density variation has amplitude 0.001, with a maximum at the inlet and a node at the outlet. Over acoustic crossings 8 through 16, the RMS fractional density departure fell from 0.000665 with fixed pressure to 0.0000130 with radiation. A separate half-cosine ramp from rest over 2.5 crossings (shaded) briefly raises density at the probe by 9.0% with radiation, more than the 8.1% peak under fixed pressure. After 40 crossings the maximum absolute density departure with radiation falls to 5.2 × 10⁻⁸. This deliberately fast ramp illustrates why transients must be measured before sampling loads.

[Transient metrics](results/outlet/transient.csv) · [Pulse trace](results/outlet/pulse_trace.csv) · [Quarter-wave trace](results/outlet/mode_trace.csv) · [Ramp trace](results/outlet/ramp_trace.csv)

Additional comparisons use longer reference domains measured at the same physical stations.

* A [localized 3-D pressure packet](results/outlet/packet.csv) reaches the exit obliquely. The initial Gaussian is centered 20 intervals upstream with a three-interval standard deviation in all directions. Over 80 steps on a 40 × 40 probe plane ten intervals upstream, peak pressure error relative to the reference peak is **10.52%** with radiation and **53.49%** with fixed pressure. Relative L2 errors are 5.44% and 40.64%. This result includes transverse periodic images.
* A [two-cycle inlet gust](results/outlet/gust.csv) travels 80 intervals at mean speed 0.06 with amplitude 0.004 and period 1,000 steps. The relative L2 error of the exit transverse velocity history is **0.55%** with radiation and **10.58%** with fixed pressure. The first peak occurs at steps 1,583 and 1,566 respectively, compared with step 1,583 in the longer domain.
* A [pressure-balanced vortex](results/outlet/vortex.csv) of core radius six travels toward the exit at speed 0.04. Four core radii upstream, the relative L2 error of the velocity perturbation is **0.33%** with radiation and **5.54%** with fixed pressure. At the exit these errors are 5.22% and 63.29%. The peak pressure error at the radiation outlet is still **33.15%** of the initial core pressure scale. Leave downstream space between the exit and any region where accurate loads are needed.

A regression check compared the earlier build (067449f) and this build on 100 successive moving-wall steps with spatially varying initial data. Forces, diagnostics and saved populations and SGS values matched exactly in open, periodic and channel modes.

## Reproduction

Use [the build instructions](README.md#run-a-short-check) first. A single command to reproduce the measurements and figures is `make -C les verify THREADS=4 OUT=../runs/verification`. The equivalent individual commands below run from the ASTRA root with NumPy and a C++20 compiler. Only the plotting step needs Matplotlib (3.6+, measured with 3.9.4). The studies run sequentially. A fresh output directory keeps previous measurements intact.

For planning, the 32³ Taylor–Green sample took 2.1 s with one worker. The larger studies used four workers. The 128³ calculation took 154 s, with a maximum resident set of 903 MiB. The smaller cylinder domain took 19, 55 and 234 s in order of increasing resolution. The 50D case took 425 s with a maximum resident set of 657 MiB. These are single measurements on the host listed above, including Python and output. Runtime varies with other load and memory bandwidth.

```sh
make check-les
python3 les/stability_study.py --plot --out runs/verification/stability
python3 les/analytic.py --out runs/verification/analytic
python3 les/outlet_study.py --out runs/verification/outlet
python3 les/taylor_green.py --cells 32 --threads 1 --out runs/verification/tgv32
for n in 64 128
do
    python3 les/taylor_green.py --cells "$n" --threads 4 --out "runs/verification/tgv$n"
done
for n in 16 24 32
do
    python3 les/cylinder.py --cells "$n" --threads 4 --out "runs/verification/cylinder$n"
done
python3 les/cylinder.py --cells 24 --upstream 25 --downstream 25 --height 50 \
    --threads 4 --out runs/verification/wide24
python3 les/validation_report.py --tgv runs/verification/tgv* \
    --cylinder runs/verification/cylinder* runs/verification/wide24 \
    --outlet runs/verification/outlet \
    --out runs/verification/report
```
