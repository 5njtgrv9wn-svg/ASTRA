# Wall-adapting local eddy viscosity

Use WALE to test whether an exterior load depends on the subgrid response to shear. It strongly reduced modeled viscosity near a stationary laminar wall in the tests below. Rotation still produces viscosity, and a coarse periodic vortex still dissipated too early. A wing calculation needs separate grid, time-step, wall-treatment and force-history checks.

**Check for alternating loads.** On a coarse fixed foil we found a growing, nearly two-step oscillation with WALE, recursive collision and diffuse markers. The [local stability study](WALE_MODES.md) reproduces the instability and tests an optional stress blend. All results on this page use the original unblended collision.

## Selection and scope

Rebuild with `make les`, restart Python and put the ASTRA `les` directory on `PYTHONPATH`. Set all three closure arguments explicitly.

```python
from astra_les import Flow

shape = (48, 24, 32)
print(Flow.grid_bytes(shape, "radiation", sgs="wale"))
with Flow(shape, dx=.005, dt=.00004, rho=1.2, nu=1.5e-5,
          velocity=(5., 0., 0.), boundary="radiation", collision="recursive",
          sgs="wale", cs=0., cw=.5) as flow:
    flow.trial()
    flow.commit()
    print(flow.config.sgs, flow.config.cw, flow.fields()["nu_sgs"].max())
```

* The default is unchanged, `sgs="smagorinsky", cs=.16, cw=None`. For a molecular control set `cs=0.` alone. WALE requires `cs=0.` and a finite dimensionless `0 < cw <= 1` whose square is representable. The upper bound is an input guard. The comparison fixes $C_w=0.5$ from the [original coefficient study](https://gibbs.science/les/handouts/nicoud_ducros_1999.pdf#page=16), which also reports some grid dependence. No coefficient was fitted to these tests.
* Both [collision rules](METHOD.md#collision-and-sgs-closure) support WALE on uniform `periodic`, `open` and `radiation` grids. Free flow, [all three diffuse marker kernels](README.md#choosing-a-diffuse-marker-kernel) and exterior [sharp surfaces](SURFACE.md) are supported. Plane channels, sealed interiors and two-level grids reject WALE. Their wall or overlap gradient stencils would need separate treatment.
* The extra first-moment buffer adds 24 bytes per site to `Flow.grid_bytes`. Allow additional sparse scratch for sharp walls, including three doubles per affected site and a wider undo list. The checkpoint still stores 19 populations and the latest subgrid viscosity per site. The first-moment buffer is reproducible from the populations.
* Unblended WALE uses version 7 checkpoints for free flow and markers, version 8 for sharp surfaces with link history. The [experimental stress blend](WALE_MODES.md#opt-in-stress-blend) adds two scalar buffers and uses versions 9 and 10. Loading requires explicit closure, coefficient, collision, boundary and marker settings. Existing checkpoints keep versions 3 through 6. Older native libraries lack the WALE constructor. The wrapper detects this before advancing flow.

## Tensor and scales

The [implementation](wale.h) uses the [Nicoud and Ducros model](https://doi.org/10.1023/A:1009995426001) with filter width equal to the cubic spacing $h$. Let $G_{ij}=\partial u_i/\partial x_j$ and use **matrix multiplication** for $G^2=GG$. Form

$$
S=\tfrac12(G+G^\mathsf{T}),\qquad
D=\tfrac12(G^2+(G^2)^\mathsf{T})-\tfrac13 I\,\operatorname{tr}(G^2),
\qquad a=S:S,\quad b=D:D.
$$

The full strain enters $a$, including any dilatation in the weakly compressible velocity. [Equation 13](https://gibbs.science/les/handouts/nicoud_ducros_1999.pdf#page=13) gives the kinematic viscosity in m²/s.

$$
\nu_t=(C_w h)^2\frac{b^{3/2}}{a^{5/2}+b^{5/4}}
     =(C_w h)^2\frac{b^{1/4}}{1+(a/\sqrt{b})^{5/2}}\quad(b>0).
$$

For $b=0$ use zero, including quiescent flow. There is no dimensional small constant, viscosity floor, backscatter, wall damping factor or clipping. The lattice gradient is $\Delta t\,G$. The lattice viscosity is $\nu_t\Delta t/h^2$ and the shear relaxation time is

$$
\tau=\tfrac12+3(\nu+\nu_t)\Delta t/h^2.
$$

The bulk relaxation stays unchanged. The full trace in the WALE invariant and the deviatoric stress used in collision have different roles.

Three limits matter for wall motion.

* Incompressible simple shear has $G^2=0$ and zero modeled viscosity. At a smooth, stationary, no-slip wall with finite nonzero shear, the leading gradient has only tangential velocity derivatives along the normal. Thus $D=O(d)$ at distance $d$, giving $\nu_t/h^2=O(d^3)$ when the flow is resolved. A sample one interval from this wall can consequently scale like $h^5$.
* Rigid rotation about an axis gives $a=0$ and $b=2\Omega^4/3$. Its modeled viscosity is $(C_w h)^2(2/3)^{1/4}|\Omega|$. The continuum strain stress still vanishes. Rotation combined with shear can produce both stress and viscosity.
* A centered derivative misses a grid-scale alternating velocity. A homogeneous span plane has zero span derivative, as does a two-site periodic span. WALE can supply little damping to such modes. Check [short-wave stability](STABILITY.md), spectra and span resolution separately.

## Wall stencils and trials

Each free predictor first gathers velocities from the incoming streamed populations for this step. A second pass forms centered gradients, then relaxes the same populations. Periodic axes wrap. The inlet sample uses the current velocity command. The open outlet copies the adjacent velocity and the radiation outlet uses its propagated characteristic state. Each end plane copies the adjacent collision viscosity.

**Diffuse markers.** Collision precedes the marker velocity correction. `nu_sgs` is the actual collision viscosity, so it can differ from a gradient computed on the final projected field. Repeated marker trials reuse the same free predictor.

**Sharp exterior.** Each trial recomputes incoming populations for intercepted links, changing occupancy, released links and mass corrections. An axial link cut at fraction $q$ supplies the prescribed velocity interpolated on the triangle at that intersection, even if a thin body leaves the opposite endpoint fluid. A clear link supplies its active neighbor velocity with $q=1$. On each axis use the secant

$$
\partial_j u \simeq (u_+-u_-)/[h(q_++q_-)].
$$

This is exact on affine fields and generally first order for unequal distances. A cut arbitrarily close to just one endpoint does not amplify a one-sided difference. A combined length of $10^{-8}h$ or less rejects the trial to avoid a collapsed stencil. Passing this numerical guard gives no assurance that a gap is resolved.

The [surface correction](surface.h) updates collision on the changed sites **and one ring of face neighbors**. This suffices because collision preserves velocity and density. Solid sites have zero viscosity and supply no accepted gradient samples. End-plane extrapolations are reconstructed after the update. The undo list covers the ring as well as the cuts. Rejected and repeated trials leave the committed state untouched. The [load and work conventions](SURFACE.md#cut-links-and-load-transfer) are unchanged. Modified stresses affect subsequent streaming and loads.

## Measured comparisons

All three comparisons use recursive collision. The study holds the flow inputs and resolution fixed across closures. The logarithmic panel shows the mean viscosity ratio within one spacing of each cylinder. The right panel starts at $t=0.5$ to separate the startup transient, which is retained in the tables.

![Eddy viscosity falls faster at the fixed wall than the rotating wall. Both 64 cubed vortex calculations lose energy early.](results/wale/comparison.svg)

### Oscillating sheet

The [periodic Stokes solution](VALIDATION.md#oscillating-immersed-sheet) specifies a 1 m gap, a 1 Hz sheet velocity of amplitude 0.08 m/s, density 1.2 kg/m³ and $\nu=\pi/36$ m²/s. Use `4 × 4 × N` sites, an aligned linear marker sheet, one projection pass, $N^2$ steps per period and three periods. Extract velocity and **two-sided** reaction per area over the last period. Force error is the magnitude of the complex relative error, $|F/F_{\rm exact}-1|$. Phase is the argument of the same ratio before subtraction.

| N | Peak $\nu_t/\nu$ Smagorinsky | Peak $\nu_t/\nu$ WALE | WALE velocity L2 error | WALE force error | Phase difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 9.42e−4 | 2.70e−8 | 13.79% | 15.63% | +5.07° |
| 24 | 2.84e−4 | 1.08e−9 | 7.71% | 8.09% | +2.96° |
| 48 | 7.82e−5 | 3.92e−11 | 4.03% | 4.11% | +1.58° |

The peaks span all sites in the final period. WALE and the molecular control differ by less than $1.5\times10^{-14}$ in the relative velocity and force errors. Weak compressibility leaves a small nonzero viscosity. At the 12-site peak, the final field gave a centered normal strain at the sheet of about $-4.0\times10^{-6}$ s⁻¹. Even with negligible modeled viscosity and marker slip, the coarse force is inaccurate. See [all three closures](results/wale/sheet.csv).

### Sharp rotating annulus

Use the [circular Couette solution](SURFACE.md#tangential-shear-in-circular-couette-flow) with radii 1 and 2 m, inner angular velocity 0.1 rad/s and $\nu=0.1$ m²/s. Hold the polygons fixed while prescribing tangential material velocity. Run one diffusion time with $h=1/N$ m and $\Delta t=1/N^2$ s. For azimuthal speed $V=Ar+B/r$ the local gradient has off-diagonals $-V/r$ and $V'$ in radial and tangential axes. Hence $a=(V'-V/r)^2/2$ and $b=2(VV'/r)^2/3$. Only the stationary cylinder has $V=0$ at the wall.

| N | Moving $\nu_t/\nu$, Smagorinsky | Moving, WALE | Fixed, Smagorinsky | Fixed, WALE | WALE velocity L2 error | WALE torque difference |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 3.26e−3 | 9.83e−4 | 1.22e−3 | 1.89e−5 | 1.541% | −0.228% |
| 8 | 9.28e−4 | 3.04e−4 | 2.86e−4 | 6.01e−7 | 0.363% | −0.0488% |
| 16 | 2.49e−4 | 8.51e−5 | 6.90e−5 | 2.10e−8 | 0.0687% | +0.00208% |

Viscosities are final-step arithmetic means over active gap sites less than $h$ from the respective circular wall. Torque difference is the mean inner torque over the last quarter divided by $-4\pi\rho\nu B h$, minus one. Fixed-wall WALE viscosity decreased by factors of 31.5 and 28.7 with refinement, close to the predicted factor of 32. The moving-wall value remained about 34% of Smagorinsky at $N=16$. Smagorinsky had the smaller absolute torque error at $N=4,8$. The [full results](results/wale/couette.csv) include the control without subgrid viscosity.

### Three-dimensional Taylor–Green vortex

The [periodic Re = 1600 case](VALIDATION.md#three-dimensional-taylorgreen-vortex) uses the same initial fields and sampling interval as the archived [recursive Smagorinsky history](results/recursive/tgv_history.csv). Reference decay comes from [van Rees et al., Fig. 8](https://doi.org/10.1016/j.jcp.2010.11.031), with energy inferred by integration. Use 1,200 and 2,200 steps to $t=10$, sample every 0.05 and compare at the 14 nonzero reference times. Define $\epsilon=-dK/dt$ by a second-order difference of the measured energy per unit mass. The reference peak is near $t=9$ and $K(10)\simeq0.07448$.

| Grid | Closure | RMS error in $\epsilon$ | RMS error in $K$ | $K(10)$ | Final difference | Peak $\epsilon$, $t>0$ | Peak time |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32³ | Smagorinsky | 0.004563 | 0.025612 | 0.048115 | −35.40% | 0.01312 | 6.20 |
| 32³ | WALE | 0.004376 | 0.023349 | 0.050894 | −31.67% | 0.01285 | 6.10 |
| 64³ | Smagorinsky | 0.002260 | 0.012030 | 0.061016 | −18.08% | 0.01135 | 8.40 |
| 64³ | WALE | 0.001959 | 0.010233 | 0.063168 | −15.19% | 0.01188 | 8.40 |

The WALE runs reduced both RMS errors, but energy loss still occurred early. At 64³ the largest sampled local $\nu_t/\nu$ was **21.8 for WALE** and 4.39 for Smagorinsky. Peak spatial means were 1.11 and 0.773 times molecular viscosity. A large pointwise coefficient alone cannot measure global energy loss. Local strain, numerical dissipation and pressure work all matter.

Equilibrium startup gives large one-sided initial derivatives. WALE measured 0.01308 and 0.04367 at $t=0$ compared with $3\nu/4=0.00046875$ for the initial incompressible molecular rate. The [complete WALE history](results/wale/tgv_history.csv) includes this transient. Across the [four records](results/wale/tgv_summary.csv), sampled Mach numbers stayed below 0.090 and absolute relative mass drift below $8.2\times10^{-14}$. These coarse tests establish neither convergence at high Reynolds number nor turbulent wall-load accuracy.

## Reproduction

From the ASTRA root use Python with NumPy. Only the optional `--plot` flag needs Matplotlib. Use a fresh output directory.

```sh
make les
make check-les PYTHON=python
python les/wale_study.py --out runs/wale --plot
```

The [study](wale_study.py) uses one lattice worker. Reuse existing 32³ and 64³ runs with `--reuse-tgv runs/wale/raw` and a different `--out`. For only a periodic case, use `python les/taylor_green.py --cells 32 --collision recursive --sgs wale --cs 0 --cw 0.5 --out runs/one-vortex`.

The [short tests](test_wale.py) compare a separate NumPy implementation of the full collision, including random three-dimensional inputs, with the native solution. For an initial regularized equilibrium with unit density and affine velocity $Gx$ in lattice units, fourth-order quadrature gives the post-stream density and gradient

$$
r'=1-\operatorname{tr}G+\tfrac12[(\operatorname{tr}G)^2+\operatorname{tr}(G^2)],\qquad
G'=[(1-\operatorname{tr}G)I-G]G/r'.
$$

These expressions check shear, rotation, extension and a general gradient with independent spacing and time-step changes. For $u=(5z,2xz,0)$ one has $b=50z^2$. Sampling one interval from the virtual no-slip plane checks that $\nu_t/h^2$ falls eightfold on halving $h$. Additional tests cover inactive donors, analytical box intersections, a subcell-thick section, a collapsed stencil, occupancy changes, impulse, work, rollback, restart and invalid inputs.

For a separate compatibility check, point `python les/wale_study.py --compare-legacy /path/to/previous/les` at a **trusted, built** pre-WALE checkout. This loads its wrapper and native library in the same process. Using revision `1de93dcddc890e87efb9ddfe0d5322fea6f550c3` on the same host, 72 combinations of previous boundary, collision, wall and coefficient settings matched for six successive steps each. All 432 pairs of returned force arrays and complete checkpoint archives were byte-identical. Different compilers, architectures or NumPy versions may produce different bytes.
