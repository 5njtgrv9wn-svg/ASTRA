# Spanwise shear stress and alternating drag

**A fixed body reproduces the drag oscillation.** The 16-cell chord test has a rapidly growing lattice mode concentrated near the nose. A pressure or speed guard alone can miss it. This diagnostic uses one fluid, zero wall velocity, and no structural solution. Its purpose is to detect unreliable forces before using them to infer vibration or stability.

![Raw drag at onset, RMS alternating drag in each 100-step block and observed activation of the stress blend](results/wale_modes/diagnostic.svg)

The experimental blend reduced the 8–10 kHz drag RMS by a factor of about 2,500. It also reduced mean drag by 5.2% and substantially changed the slower loads. **The quieter record still needs physical validation.**

## Opt-in stress blend

The experimental setting `hrr="defect"` requires `collision="recursive"`, `sgs="wale"`, `cs=0` and a valid `cw`. It operates on uniform periodic, open and radiation grids with free flow, diffuse markers or an exterior sharp wall. It leaves the WALE viscosity law intact. It can still change drag and resolved dissipation. Use it for sensitivity studies alongside the original solution.

    from astra_les import Flow

    model = dict(hrr="defect", sgs="wale", cs=0., cw=.5, collision="recursive")
    with Flow((48, 24, 32), .005, .00004, 1.2, 1.5e-5, velocity=(5., 0., 0.),
              boundary="radiation", **model) as f:
        f.trial()
        f.commit()
        beta = f.hrr_weights()
        print(beta[1:-1].mean(), beta.max())

`hrr_weights()` copies the last accepted dimensionless field in x, y, z order. At startup and on imposed end planes or excluded sites it is zero. Omit those sites when calculating averages. A sharp-wall trial stores sparse corrections until commit. Retrials, rejected states and rollback leave the accepted weights intact. `Flow.grid_bytes(shape, boundary, sgs="wale", hrr="defect")` includes 16 additional bytes/site for two weight fields. Allow extra memory for sharp-wall scratch, Python arrays and output. Opted-in checkpoints store one weight field and use versions 9 and 10 for diffuse/free and sharp flow respectively. The default `hrr=None` preserves the previous archive formats. Rebuild the native library and restart Python before enabling the feature.

## Reproduce the diagnostic

Build the optional LES library and run from the ASTRA root. NumPy is required. The local eigenproblem additionally uses SciPy and drawing a figure requires Matplotlib. All simulations use one lattice worker.

    make -C les
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    python3 -m unittest discover -s les -p test_wale_modes.py
    python3 -m unittest discover -s les -p test_hrr.py
    python3 les/wale_modes.py controls --out runs/wale-modes
    python3 les/wale_modes.py controls --hrr defect --out runs/wale-hrr
    python3 les/wale_modes.py section --out runs/wale-modes
    python3 les/wale_modes.py foil --steps 20000 --out runs/wale-modes
    python3 les/wale_modes.py tangent --out runs/wale-modes
    python3 les/wale_modes.py foil --steps 20000 --hrr defect --out runs/wale-hrr
    python3 les/hrr_study.py --forces runs/wale-modes/foil.csv runs/wale-hrr/foil.csv --out runs/wale-loads --plot
    python3 les/hrr_study.py --out runs/hrr-accuracy

The [script](wale_modes.py) assembles the marker coordinates and uses explicitly specified flow conditions. The foil generates its own checkpoint at step 3,750 for the tangent calculation. Use separate output directories for different models. CSV rows record every accepted step and JSON diagnostics sample every hundredth step. A full-state checkpoint uses about 48 MB. The diagnostic injects synthetic populations only in periodic control boxes and the local tangent probe. Use only a checkpoint produced by this same test and build.

Omit `--steps` for the shorter 4,200-step burst test. The [accuracy and force reports](hrr_study.py) expect fresh directories. The force report requires the two matching 20,000-step records. The optional compatibility test `python3 les/wale_study.py --compare-pre-hrr /path/to/prior/les` requires a trusted earlier WALE build compiled on the same host. It imports the earlier Python wrapper and loads its native code.

To redraw the figure directly from its [onset samples](results/wale_modes/onset.csv) and [100-step blocks](results/wale_modes/blocks.csv), use

    python3 les/hrr_study.py --plot-from les/results/wale_modes --out runs/wale-replot

### Geometry and measurement

The foil has a 0.08 m chord, 0.16 m span, zero incidence and the [scaled sharp-edge NACA 0012 thickness law](https://tmbwg.github.io/turbmodels/naca0012_val.html). The 13 chord stations are cosine distributed from 0.0005 to 0.997 chord, with straight segments and four layers on the end caps. The wet quadrature uses segment midpoints subdivided by length, 36 rows across 32 lattice intervals and 1,728 markers including the tips. The section control uses one homogeneous periodic span cell, 44 markers and no tip faces. Even the maximum thickness spans fewer than two lattice intervals. This is a severe under-resolution test.

| Quantity | Value |
| --- | --- |
| Air density and kinematic viscosity | 1.2 kg/m³ and 1.5 × 10⁻⁵ m²/s |
| Speed and chord Reynolds number | 6 m/s and 32,000 |
| Box and cubic spacing | 97 × 64 × 48 sites and 5 mm |
| Nominal leading edge and midplane | x/h = 24 and z/h = 23.5 from the first site |
| Time step, speed in lattice units | 50 μs and 0.06 |
| Inlet | 800-step half-cosine ramp and 0.018 m/s vertical sine gust at 12 Hz for two cycles |
| Boundaries | Radiation outlet and periodic y and z |
| Collision and SGS | Recursive, WALE with $C_w=0.5$, $C_s=0$ |
| Immersed wall | Roma kernel, four projected impulse passes |

The drag coefficient uses the nominal plan area, $C_D=F_x/(\rho U^2 c b/2)$. The last-window RMS in 0.4–0.5 cycles per step uses the untapered one-sided power spectrum after subtracting the mean. It can include leakage from low-frequency trends. A complementary time-local indicator is $a_n=(x_n-2x_{n-1}+x_{n-2})/4$. A harmonic at $f$ cycles per step contributes a fraction $\sin^2(\pi f)$ of its amplitude. The 100-step RMS uses the 98 second differences entirely inside each block. All loads remain unfiltered in the flow and force record.

## Two distinct mechanisms

The stored populations are postcollision. Write $P$ for the deviatoric part of the second moment relative to equilibrium after streaming, $g=1-1/\tau$ and $\tau=1/2+3(\nu+\nu_t)\Delta t/h^2$. The molecular $\tau_0$ is 0.50009. In simple shear [WALE](WALE.md) contributes zero viscosity, so $g=-0.9996400648$.

### A hidden stationary stress

Use lattice density one, zero velocity and the positive initial populations

$$
f_q=w_q\left(1+9a\,c_{qx}c_{qy}(-1)^y\right),\qquad a=0.05.
$$

The perturbation has zero mass and momentum. Its only nonzero second moment is $P_{xy}=P_{yx}=a(-1)^y$. Only the four xy diagonals carry this term. They all change y parity on streaming and have no z component. Their stress therefore changes sign during streaming, then changes sign again during relaxation. Arbitrary z modulation also survives these operations. The centered velocity gradient and WALE viscosity remain zero.

$$
a_{n+1}=(1/\tau_0-1)a_n.
$$

This is a very slow decay. After 512 steps the analytical amplitude is 0.04158348 and the native velocity remains zero. The reference state itself does not amplify this isolated mode. The control demonstrates why a velocity-only diagnostic is insufficient. A pure longitudinal *momentum* checkerboard behaves differently. Its sign reverses every step because every velocity carrying that momentum streams across exactly one layer and collision preserves momentum.

A planar Roma projection on a uniform wall has the linearized velocity map $I-ww^\mathsf{T}/(w^\mathsf{T}w)$, where $w$ contains the three normal interpolation weights. A half-site wall has zero overlap with a longitudinal velocity checkerboard. The code assembles independent 1-D moment matrices for normal and tangential motion and compares their predicted momenta and wall impulses with the native solver. The tested planes alone have no growing mode. The [uniform-flow symbol](stability_study.py) also checks tilted waves. Some tilted waves have weak growth even at the reference viscosity, which precludes a general stability claim.

More generally, hold density and geometry fixed. For interpolation matrix $J$, diagonal mass $R$, positive marker areas $a$, $M=JR^{-1}J^\mathsf T$ and $D=\operatorname{diag}(a/(Ma))$, the normalized spread has $DMa=a$. Nonnegative $DM$ therefore has spectral radius one, by similarity to a row-stochastic matrix. It is also similar to the positive semidefinite $D^{1/2}MD^{1/2}$. Hence the frozen projection $I-R^{-1}J^\mathsf T D J$ is a contraction in the mass norm. This argument does not cover density perturbations or collision.

### Feedback through eddy viscosity

At a fixed incoming state, the derivative of the retained shear stress with respect to lattice eddy viscosity is

$$
\frac{\partial(gP)}{\partial\nu_t}=\frac{3P}{\tau^2}.
$$

This derivative can become large if the transported stress departs strongly from its resolved-gradient estimate. The diffuse projection preserves the stress and updates third moments with the projected velocity. The [diagnostic derivative test](test_wale_modes.py) varies $C_w$ at fixed initial populations, including a moving projection, and checks all nineteen sensitivities against the independently reconstructed moments.

The tangent command freezes the state at step 3,750, inside the growth episode. It extracts sites $[16,36)\times[22,42)\times[16,32)$, includes the markers inside that box and uses periodic local streaming. The outer two cell layers are fixed against perturbations. A centered directional difference of the actual step uses a peak population perturbation of $10^{-7}$. The 19 populations on the inner 16 × 16 × 12 sites give a 58,368-dimensional real operator. SciPy's Arnoldi solve targets the pair of eigenvalues with smallest real part.

This is a projected derivative at a transient state. Local periodic boundaries, the shortened marker support and the frozen exterior all affect it. The eigenvalue describes a local time scale. Only comparison with the evolving calculation can connect it to the observed burst. No physical flutter speed follows from this eigenproblem.

## Diagnostic evidence

In a fixed-wing replay, the [peak incoming stress](results/wale_modes/precursor.json) $|P_{xy}|$ near the leading edge increased from 0.0825 at step 3,000 to 0.1631 at step 3,400 and 0.2408 at step 3,750. These dimensionless values come from streaming the committed populations to the next collision, in the box below. At the last peak, three neighboring y cells had stresses +0.241, −0.241 and +0.216. A resolved-gradient estimate at the center was only −0.00135. Some populations were already negative at step 3,400. The speed and density bounds still passed.

The largest alternating speed increased from about 0.0010 m/s at step 3,700 to 0.252 at 3,800 and 3.70 at 3,900. At 3,800 the hot spot lay near $(24,30,25)$ in zero-based lattice indices, with the largest signal in the spanwise component. A one-cell span control stayed quiet. The comparison separates a three-dimensional numerical mechanism from motion of a structure.

| Local derivative probe | Magnitude per step | Frequency in cycles/step |
| --- | ---: | ---: |
| Reference | 1.07257 | 0.49399 |
| Peak perturbation $10^{-8}$ | 1.07257 | 0.49399 |
| Smaller 15 × 16 × 14 box | 1.07117 | 0.49394 |
| Projection omitted at the same frozen state | 1.07735 | 0.49488 |

The [reference residual norm](results/wale_modes/tangent.json) was below $5\times10^{-7}$. Further probes start with its normalized complex eigenvector $v$ and report $\|J^{100}v\|^{1/100}$. Their rates apply to this mode over a finite interval. They do not bound the spectral radius of the modified operator.

| Change to the frozen operator | Measured modal rate |
| --- | ---: |
| Original derivative | 1.07257 |
| Hold the local eddy viscosity fixed in the derivative | 0.98999 |
| Subtract the reference raw xy second moment | 0.98611 |
| Use the defect blend below, differentiating the weight too | 0.98047 |

The xy subtraction preserves mass and momentum and changes the reference state of the derivative. It is a diagnostic manipulation. Removing the raw xy moment in a production calculation would alter the solution. The blend probe uses the original contaminated state. These results implicate interaction between large kinetic stress and local eddy feedback. They leave open the initial source of the unusually large stationary stress and the behavior of different grids and offset phases.

## Accuracy cost of stress blending

The blend combines the incoming deviatoric stress with its Chapman–Enskog approximation, using the same streamed velocity gradients as WALE. In lattice units,

$$
P_{\rm FD}=-\frac{\rho\tau}{3}\operatorname{dev}(G+G^\mathsf{T}),
\qquad
P^\star=g\left[P-\beta(P-P_{\rm FD})\right].
$$

The published hybrid recursive regularization (HRR) convention typically uses $\sigma=1-\beta$. A separate constant-weight control uses $\beta=0.005$ for the analytical comparison only. The implemented option uses an experimental local weight derived here. Set $B=P-P_{\rm FD}$ and use

$$
D=\frac{9}{4\rho^2}B:B,\qquad
\beta=\frac{D}{1+D}.
$$

The quadratic population defect $\frac12\sum_q(\delta f_q)^2/(\rho^2w_q)$ with $\delta f_q=\frac92 w_q\mathbf{c}_q^\mathsf{T}B\mathbf{c}_q$ gives this $D$ by fourth-order isotropy and zero trace. The weight is bounded. Its contribution to the reconstructed stress is cubic in a small defect. This preserves the linearized operator about uniform equilibrium, including its weaknesses. The rule supplies neither a discrete entropy inequality nor a positivity guarantee. For the hidden xy control, the amplitude becomes $(1/\tau_0-1)a_n/(1+4.5a_n^2)$.

A smooth transverse velocity wave isolates the cost of the constant blend. For $x$ propagation, $m$ transverse momentum, $p$ the mixed stress, $C=\cos k$ and $S=-i\sin k$, the two-state map at rest is

$$
m'=\frac{2+C}{3}m+S p,\qquad
p'=g\left[(1-\beta)(S m/3+C p)+\beta\tau S m'/3\right].
$$

Use the slowly decaying eigenvalue $\lambda$ and $\nu_{\rm eff}=-\log|\lambda|/k^2$. Both treatments approach the specified viscosity at long wavelength. At the very small reference viscosity even a half-percent constant blend contributes appreciable extra damping on finite grids.

| Wavelength in cells | Original $\nu_{\rm eff}/\nu$ | Constant blend | Defect blend |
| ---: | ---: | ---: | ---: |
| 8 | 1.05237 | 3.19737 | 1.05237 |
| 16 | 1.01291 | 1.54959 | 1.01291 |
| 32 | 1.00322 | 1.13740 | 1.00322 |
| 64 | 1.00080 | 1.03435 | 1.00080 |

The amplitudes here are $10^{-5}$ in lattice units. The [original](results/wale_modes/controls.json) and [blended](results/wale_modes/defect-controls.json) single-step gains measured over 100 steps agreed with the independent shear symbol within $2\times10^{-13}$. The hidden stress test with the blend reached 0.01274184 after 512 steps. Errors against the nonlinear recurrence were below $5\times10^{-16}$ even with a uniform velocity of 0.06 and cosine modulation of period three in z.

## One-second fixed-wing test

The [force comparison](results/wale_modes/force.json) uses 14,001 samples from 0.3 to 1 s, inclusive. Each coefficient uses the same nominal plan area. The low band ends at twice the chord frequency $U/c$. The high band starts at 80% of Nyquist. RMS values exclude the mean. No frequency band is assumed to contain purely physical or purely numerical energy.

| Quantity | Original | Defect blend |
| --- | ---: | ---: |
| Mean drag coefficient | 0.20824 | 0.19740 |
| RMS drag, 8–10 kHz | 0.035818 | 0.00001435 |
| Drag variance in 8–10 kHz | 81.892% | 0.000753% |
| Drag correlation at one time step | −0.63779 | +0.999992 |
| RMS drag second difference / 4 | 0.035815 | 0.000000293 |
| RMS drag through 150 Hz | 0.016811 | 0.005224 |
| Mean lift coefficient | 0.00282 | 0.00896 |
| RMS lift through 150 Hz | 0.030112 | 0.024590 |
| RMS spanwise coefficient, all frequencies | 0.08674 | $6.1\times10^{-14}$ |

The blended high-band drag RMS was $2.64\times10^{-5}$ over steps 6,000–13,000 and $6.08\times10^{-6}$ over 13,001–20,000. Its mean lift coefficient changed from 0.00050 to 0.01742 over those same windows. A single mean or wake frequency would be sensitive to the chosen interval. The symmetric body and gust give zero net side force in a mirror-symmetric solution. The blended run preserved this symmetry to roundoff. Such a calculation may delay symmetry breaking, including physical instabilities.

The full 20,000 accepted steps covered 5,836,800,000 independent site updates. Mean $\beta$ was $2.516\times10^{-5}$. The maximum was 0.007227 at step 14,794, site (23, 32, 24). Only 0.671% exceeded 0.001. None exceeded 0.01. [Every hundredth step](results/wale_modes/defect-foil.json) gave a population minimum above 0.0156 and an alternating speed below 0.00250 m/s. Between samples there is no positivity check. Density departed from the reference by up to 9.92% during startup and local eddy viscosity reached 216 times the molecular value. The blend does not solve those limitations.

The original long record used the matching Terra rigid-wing driver and ASTRA. The blended record used the standalone geometry above. An independent unblended ASTRA pilot matched Terra's drag coefficient within $1.9\times10^{-14}$ through step 3,500 and $1.7\times10^{-5}$ through 4,200. The marker summation order and floating-point placement can differ. Expect variation in long unsteady histories, especially past the burst. Compare spectra, time windows and absolute loads together.

## Accuracy controls

The [paired results](results/wale_modes/physical.json) include every accepted activation in the reported statistics. The individual runs also write one row per accepted step. The two wall tests have analytical references. The periodic vortex uses the existing digitized dissipation reference.

| Case and error measure | Coarser grid | Finer grid | Largest absolute change in error with blend |
| --- | ---: | ---: | ---: |
| Oscillating sheet, Roma, relative complex traction | 0.23969 | 0.11917 | $2.2\times10^{-10}$ |
| Oscillating sheet, linear, relative complex traction | 0.08086 | 0.04113 | $5.9\times10^{-10}$ |
| Rotating annulus, relative inner torque magnitude error | 0.00228 | 0.000488 | $5.4\times10^{-9}$ |

The [sheet](WALE.md#oscillating-sheet) uses 24 and 48 intervals per layer. The [sharp annulus](WALE.md#sharp-rotating-annulus) uses 4 and 8 per radial gap. Both methods round to the errors shown. Activation peaked at $4.39\times10^{-8}$ or less for the sheet and $6.65\times10^{-6}$ or less for the annulus. Wall discretization still dominates.

For the $32^3$ Taylor–Green vortex at Reynolds number 1,600, peak $\beta$ was $5.48\times10^{-5}$. RMS dissipation error rose slightly from 0.00437598 to 0.00437618. Final energy at $t=10$ fell from 0.0508940 to 0.0508924, compared with approximately 0.07448 from the reference. Both dissipation peaks came early at $t=6.1$, compared with about 9. These controls bound changes for the tested flows. They do not measure the aerodynamic accuracy of a foil less than two grid intervals thick.

### Provenance and scope

The geometry routine evaluates the [NASA Turbulence Modeling Resource formula](https://tmbwg.github.io/turbmodels/naca0012_val.html). The 32,000 Reynolds number, computational domain, gust, marker resolution and observables belong to this numerical diagnostic. NASA's validation conditions are different. The SGS expression follows [Nicoud and Ducros, 1999](https://doi.org/10.1023/A:1009995426001). HRR follows [Jacob, Malaspinas and Sagaut, 2018](https://doi.org/10.1080/14685248.2018.1540879) and the [moment expressions in Spinelli et al., 2023, equations 15–17](https://elib.dlr.de/194583/2/1-s2.0-S0045793023000580-main.pdf#page=3), adapted to ASTRA's D3Q19 deviatoric moment and separate bulk relaxation. The proposed defect weight and the present diagnostics are independent work. The cited papers' own adaptive choices and validation results do not validate this weight.

The [Taylor–Green control](WALE.md#three-dimensional-taylorgreen-vortex) reuses the repository's existing reference points based on [van Rees et al., figure 8](https://doi.org/10.1016/j.jcp.2010.11.031). No article text, published figure, downloaded coordinate set or third-party implementation has been imported for the new tests. The packaged data consist of local calculations and comparisons. Optional dependencies are imported at runtime.

### Regression scope and limitations

The [regressions](test_hrr.py) check three-dimensional populations against independent raw moments, physical scaling, force and pressure work across a moving occupancy change, exact restart, repeated trials, weight visibility, and rejection of malformed state. The original speed, density and unblended stress guards remain in force. Nonfinite defects and excessive reconstructed stress also reject the candidate. Numerical damping can hide under-resolution. Check time step, grid, marker phase and wall treatment separately before drawing conclusions from an unsteady load.
