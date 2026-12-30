# Short-wave stability and recursive regularization

**For low-viscosity gust simulations like the Re = 40,000 case below, use `collision="recursive"`.** At 16 intervals per chord, the default `regularized` collision produces a 406 Hz oscillation in an empty domain driven at 37.5 Hz. Changing the collision rule reduces the RMS velocity outside the fitted gust from 1.06 m/s to 0.0000073 m/s. At both resolutions the gust arrives within 0.06° of the expected advection phase with the recursive rule.

The [recursive update](METHOD.md#recursive-regularization) changes the six independent third moments of the D3Q19 lattice. The viscosity, subgrid model, grid, inlet and outlet stay fixed in each comparison. **Some oblique and faster base flows still exhibit growth.** Check the upstream spectrum, pressure response and sensitivity to spatial and temporal refinement before interpreting unsteady loads or structural motion.

![Growth of periodic shear waves and comparison of vertical velocity histories and profiles in an empty domain](results/stability/stability.svg)

The left panel uses the axial Fourier model below. The right panels show the airfoil-scale gust test without an airfoil, at 16 intervals per chord. The lower panel covers the first two chord lengths, one dot per lattice site. A body's motion, an immersed wall and a reflected pressure wave are all unnecessary for the shear instability to occur.

## Isolating the collision rule

In uniform periodic flow at unit density and axial lattice speed $U$, introduce an infinitesimal, transversely homogeneous z-velocity wave of axial wavenumber $k$ in radians per site. Three perturbations of the post-collision state are sufficient to follow its evolution,

$$
m=\sum_i e_{iz}\,\delta f_i^*,\qquad
h=\sum_i e_{ix} e_{iz}\,\delta f_i^*,\qquad
q=\sum_i e_{ix}^2 e_{iz}\,\delta f_i^* .
$$

For second-order projection $q=m/3$. For recursive regularization the retained xz stress perturbation is $h-Um$, giving $q=(1/3-U^2)m+2Uh$. Write $C=\cos k$ and $S=-i\sin k$. One streaming and collision step gives

$$
m'=m+(C-1)q+S h,\qquad
h'=(1-1/\tau)(C h + S q)+(U/\tau)m'.
$$

Substituting $q$ gives a two-by-two matrix for $(m,h)$. The larger eigenvalue magnitude is the asymptotic amplitude ratio per step. At $U=0.06$, $\tau=0.500072$ and $k=2\pi(36/96)$, the wavelength is 2.67 sites.

| Collision | Predicted gain | Measured gain | Measured cycles per step |
| --- | ---: | ---: | ---: |
| Second order | 1.00614120 | 1.00614120 | 0.015564 |
| Recursive | 0.98807581 | 0.98807581 | 0.016171 |

The [measurement](stability_study.py) initializes a cosine of amplitude $10^{-6}$ in a 96 × 1 × 4 periodic lattice with SGS disabled. A complex least-squares fit between successive Fourier amplitudes over steps 80–240 measures the gain and phase. At orders 16, 24, 32, 36 and 42 the largest absolute complex eigenvalue error over both models is $4.8\times10^{-11}$. This confirms the source of short-wave amplification independently of the inlet, outlet and wall treatment.

[Periodic measurements](results/stability/periodic.csv) · [Gain curves for four operating points](results/stability/gain.csv)

## Empty-domain gust at physical scales

The domain is six chord lengths long, with chord $c=0.08$ m, mean speed $U_\infty=7.5$ m/s, density 1.2 kg/m³ and molecular viscosity $1.5\times10^{-5}$ m²/s. For $n$ intervals per chord the grid has $(6n+1)\times1\times4$ sites. The transverse directions are periodic and homogeneous. The physical time step is $0.06 c/(n U_\infty)$. At the inlet a 0.30 m/s sinusoidal vertical gust at 37.5 Hz and the streamwise speed both ramp from rest over 32 ms. Use the [radiation outlet](METHOD.md#radiation-outlet) and $C_s=0.16$.

A probe one chord downstream samples every step. A least-squares fit of a sine, cosine and constant over the final six periods of the 320 ms record gives the amplitude and phase. Uniform inviscid advection alone would give $-360 f c/U_\infty=-144$ degrees. The residual is everything left after the fit. Its largest nonzero spectral component is measured with a Hann window and amplitude normalization $2/\sum_j w_j$.

| Collision | $n$ | $\tau_0$ | Gust amplitude (m/s) | Phase | Residual RMS (m/s) | Largest residual frequency | Peak amplitude (m/s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Second order | 16 | 0.500072 | 0.29498 | −144.176° | 1.06250 | 406.25 Hz | 1.49337 |
| Second order | 24 | 0.500108 | 0.29430 | −144.788° | 1.13394 | 612.50 Hz | 1.45451 |
| Recursive | 16 | 0.500072 | 0.29650 | −143.949° | 0.00000728 | 112.50 Hz | 0.00000935 |
| Recursive | 24 | 0.500108 | 0.29841 | −143.985° | 0.00000402 | 112.50 Hz | 0.00000423 |

The two large peaks correspond to 0.01625 and 0.01633 cycles per step. Their physical frequencies rise almost in proportion to the sampling rate. The 37.5 Hz fitted amplitudes alone would miss this contamination. A low pressure fluctuation also provides little warning here. The pressure standard deviations for the four rows range from 0.084 to 0.110 Pa.

[Gust measurements](results/stability/gust.csv) · [Last 32 ms of the probe signal](results/stability/trace.csv) · [Final spatial profiles](results/stability/profile.csv)

## Three-dimensional growth screen

The two-by-two matrix describes only one direction of propagation and polarization. For arbitrary wave vector $\mathbf{k}$ let $B$ extract density, three momenta and five independent deviatoric second moments from the incoming populations. The collision uses only these nine inputs. Let $R$ be the derivative of the 19 post-collision populations with respect to the nine inputs, evaluated by complex-step differentiation at equilibrium. The SGS stress correction is second order in the perturbation near zero stress, so the derivative uses the molecular relaxation time. The linearized map on incoming moments is

$$
A(\mathbf{k})=B\,\operatorname{diag}\!\left[\exp(-i\mathbf{k}\cdot e_j)\right]R.
$$

This reduced matrix retains the nonzero eigenvalues of the linearized population map. Each row below uses a regular $33^3$ grid in $[0,\pi]^3$ and 20,000 random vectors in $[-\pi,\pi]^3$ from NumPy's default generator with seed 603. The growing count includes wave vectors with spectral radius above $1+10^{-9}$ out of 55,937 sampled. These counts depend on the sampling pattern.

| Base lattice velocity | $\tau_0$ | Second-order growing | Peak gain | Recursive growing | Peak gain |
| --- | ---: | ---: | ---: | ---: | ---: |
| (0.06, 0, 0) | 0.500072 | 5,570 | 1.006221 | 0 | 1.000000 |
| (0.05, 0.03, 0.015) | 0.500072 | 5,493 | 1.005514 | 7 | 1.000012 |
| (0.10, 0, 0) | 0.500072 | 9,913 | 1.017118 | 35 | 1.000493 |
| (0.06, 0, 0.0024) | 0.500072 | 5,599 | 1.006233 | 0 | 1.000000 |
| (0.06, 0, 0) | 0.500108 | 5,299 | 1.006118 | 0 | 1.000000 |
| (0.06, 0, 0.0024) | 0.500108 | 5,290 | 1.006124 | 0 | 1.000000 |
| (0.06, 0, 0) | 0.502880 | 0 | 1.000000 | 0 | 1.000000 |
| (0.06, 0, 0) | 0.505760 | 0 | 1.000000 | 0 | 1.000000 |
| (0.05, 0, 0) | 0.524000 | 0 | 1.000000 | 0 | 1.000000 |
| (0.057692, 0, 0) | 0.541538 | 0 | 1.000000 | 0 | 1.000000 |

The rows with z velocity 0.0024 freeze the inlet at peak gust for the two resolutions. The final four rows represent $Re_c=1000$ at 16 and 32 intervals per chord and $Re_D=100$ at 16 and 24 intervals per diameter with the listed lattice speeds. The final row uses the actual time step for the 50D wake below. A finite homogeneous-flow screen cannot guarantee stability at all wavenumbers, in a nonuniform flow or at a moving boundary. A damped short wave can also have a poorly predicted decay rate. Use separate resolution checks for eddies and near-wall loads.

[Three-dimensional scan with peak locations in cycles per site](results/stability/scan.csv)

### Testing the residual growth directly

The second and third rows above motivated two additional periodic simulations. Each uses a cosine velocity perturbation of amplitude $10^{-6}$ in lattice units and no SGS. In the first run the mean flow is oblique, the velocity perturbation points along x, and the domain has 4 × 64 × 64 sites. The second uses an axial mean flow, a velocity perturbation along $(0,1,-1)/\sqrt{2}$ and 64 × 32 × 32 sites. A fit to consecutive Fourier amplitudes over the last 256 intervals measures the dominant eigenvalue.

| Base velocity | Wave vector in cycles per site | Steps | Predicted recursive gain | Measured recursive gain | Measured second-order gain |
| --- | --- | ---: | ---: | ---: | ---: |
| (0.05, 0.03, 0.015) | (1/2, 1/64, 1/64) | 2,048 | 1.00001167 | 1.00001167 | 0.99997225 |
| (0.1, 0, 0) | (1/64, 15/32, 15/32) | 960 | 1.00049343 | 1.00049343 | 1.00377622 |

Both recursive modes grow in the solver. The first decays under second-order projection, even though many other wave vectors grow at the same operating point. These modes warrant attention when the flow accelerates or turns around a body. The [measurements](results/stability/oblique.csv) include complex eigenvalue errors and frequencies.

## Checks with recursive regularization

The following repeats use the same flow conditions, reference data and error definitions as the [default validation studies](VALIDATION.md). A 100-step comparison of the default collision against commit `8ef9598` with nonuniform initial fields and moving markers also gave identical forces, diagnostics, saved populations and subgrid viscosities for all four boundary conditions.

### Analytical cases

| Test | Grid | Relative errors |
| --- | ---: | --- |
| [Oblique shear wave](results/recursive/shear_wave.csv) | 48³ | 0.9363% velocity |
| [Moving sheet](results/recursive/sheet.csv) | 96 sites across gap | 5.861% velocity and 5.942% complex force, phase difference 2.31° |
| [Poiseuille flow](results/recursive/channel.csv) | 48 sites across height | 0.03469% velocity and 0.00564% pressure slope |

The 24-site sheet force error is 23.97% with recursive regularization. Its reduction to 11.92% at 48 sites is similar to the [original refinement](VALIDATION.md#oscillating-immersed-sheet). The recursive option leaves the need for wall resolution unchanged.

### Outlet tests

| Error metric | Fixed pressure | Radiation |
| --- | ---: | ---: |
| [Normal pulse](results/recursive/outlet/pulse.csv), 192 intervals, Mach 0.0866, peak echo | 75.04% | 1.25% |
| [Three-dimensional pressure packet](results/recursive/outlet/packet.csv), peak echo | 53.62% | 10.54% |
| [Two-cycle gust](results/recursive/outlet/gust.csv), relative L2 exit velocity error | 10.58% | 0.545% |
| [Vortex](results/recursive/outlet/vortex.csv), relative L2 velocity error four core radii upstream | 5.54% | 0.327% |

The peak pressure error at the exit in the vortex case still reaches 33.06% of the core pressure scale with radiation. Keep the outlet away from the region of interest and repeat with a larger domain. See the [transients](results/recursive/outlet/transient.csv) and [pressure histories](results/recursive/outlet.svg).

### Taylor–Green vortex

The [Re = 1600 comparison](VALIDATION.md#three-dimensional-taylorgreen-vortex) uses the same 14 positive times on each grid. The 768³ pseudo-spectral reference from [van Rees et al., Fig. 8](https://doi.org/10.1016/j.jcp.2010.11.031) gives a sampled peak $\epsilon\approx0.01286$ at $t\approx9$ and an inferred $K(10)\approx0.074480$.

| Grid | Steps | RMS error in $\epsilon$ | RMS error in $K$ | $K(10)$ | Final energy difference | Peak $\epsilon$ for $t>0$ | Peak time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32³ | 1,200 | 0.004563 | 0.025612 | 0.048115 | −35.40% | 0.01312 | 6.20 |
| 64³ | 2,200 | 0.002260 | 0.012030 | 0.061016 | −18.08% | 0.01135 | 8.40 |
| 128³ | 4,200 | 0.001071 | 0.004237 | 0.069962 | −6.07% | 0.01205 | 8.15 |

Both RMS errors fall with refinement. The early dissipation peak and excess energy loss persist. On 128³ the default projection gave an RMS dissipation error of 0.001047 and a final energy difference of −6.23%. The recursive rule slightly increases one error and decreases the other. The initial transient remains large at 64³, including a briefly negative decay rate of −0.000757 at $t=0.1$. Across these three recursive runs the sampled local Mach number stayed below 0.108 and maximum absolute relative mass drift below $1.6\times10^{-13}$. The 128³ run took 161 s with four workers and a maximum resident set of 903 MiB.

![Recursive Taylor–Green energy and dissipation histories compared with the independent spectral reference](results/recursive/tgv.svg)

[Grid summaries](results/recursive/tgv_summary.csv) · [Reference comparisons](results/recursive/tgv_comparison.csv) · [Sampled histories](results/recursive/tgv_history.csv)

### Cylinder wake

The [Re = 100 case](VALIDATION.md#periodic-shedding-behind-a-circular-cylinder) repeats the 50D × 50D domain with 24 intervals per diameter, one homogeneous periodic span plane, 76 immersed markers, a steady velocity inlet and a fixed-pressure outlet. SGS is off. The independent overset calculation uses the same domain size and Cartesian spacing with an additional body grid and different boundary treatment.

| Result | Mean drag coefficient | RMS lift coefficient | Strouhal number |
| --- | ---: | ---: | ---: |
| [Aarnes et al., Table 1](https://arxiv.org/pdf/1806.06776#page=14) | 1.347 | 0.234 | 0.166 |
| Second order | 1.39584 | 0.24321 | 0.16203 |
| Recursive | 1.39534 | 0.24281 | 0.16204 |
| Recursive difference from reference | +3.59% | +3.77% | −2.38% |

The recursive run passes the time-history checks over $60\le tU/D\le110$. Seven complete lift cycles give a period coefficient of variation of 0.137%. Dividing the complete-cycle record in half gives lift RMS values that differ by 0.062% of the combined RMS. The spectral estimate of $St$ is 0.16187. Mean RMS slip is 0.0952% of the inlet speed and maximum slip is 0.286%. The mean inlet minus outlet flux is 0.0289% of the nominal throughflow, subject to the same plane-sampling and storage limitations as the default case.

Both collision rules give similar loads at this viscosity. The discrepancy with the reference exceeds the change between collision rules. The run lasted 476 s with four workers and a maximum resident set of 657 MiB. The test checks an integrated laminar load with suppressed spanwise variation. It cannot establish the accuracy of a turbulent wing load or the onset of flutter.

![Spanwise vorticity and lift history in the recursive cylinder run](results/recursive/cylinder.svg)

[Wake summary and checks](results/recursive/cylinder_summary.csv) · [Sampled force history](results/recursive/cylinder_history.csv)

## Reproduction

Use the [library build and test instructions](README.md#run-a-short-check) first. Run the following from the ASTRA root with NumPy and Matplotlib 3.6 or newer installed. Each output folder must be new. The stability comparison alone takes seconds on the [test machine](VALIDATION.md). The larger flow cases use four workers and take minutes.

```sh
python3 les/stability_study.py --plot --out runs/comparison/stability
python3 les/analytic.py --collision recursive --out runs/comparison/analytic
python3 les/outlet_study.py --collision recursive --out runs/comparison/outlet
python3 les/taylor_green.py --collision recursive --cells 32 --threads 1 \
    --out runs/comparison/tgv32
for n in 64 128
do
    python3 les/taylor_green.py --collision recursive --cells "$n" --threads 4 \
        --out "runs/comparison/tgv$n"
done
python3 les/cylinder.py --collision recursive --cells 24 --upstream 25 \
    --downstream 25 --height 50 --threads 4 --out runs/comparison/wide24
python3 les/validation_report.py --collision recursive \
    --tgv runs/comparison/tgv32 runs/comparison/tgv64 runs/comparison/tgv128 \
    --cylinder runs/comparison/wide24 --outlet runs/comparison/outlet \
    --out runs/comparison/report
```
