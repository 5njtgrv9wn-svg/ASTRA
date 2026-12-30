# Numerical method and load convention

## Scales and time levels

The physical grid spacing is $h$ and the physical time step is $\Delta t$. In lattice units they both equal one. With speed scale $c=h/\Delta t$, physical velocities divide by $c$ and densities divide by reference density $\rho_0$. The lattice sound speed is $1/\sqrt{3}$. Gauge pressure in Pa is $\rho_0 c^2(r-1)/3$ for lattice density $r$. Thus the modeled sound speed is tied to the time step. This weakly compressible formulation targets low-Mach flow and does not predict real gas acoustics or shocks.

A committed state contains post-collision populations for all 19 directions and the latest subgrid viscosity. Streaming, collision and open boundaries give a wall-free predictor. Motion and load can be iterated to the external controller's tolerance using this same predictor. Repeating a trial first restores the exact predictor values on the previous support.

The default diffuse projection at the new wall position and velocity completes the physical step and retains the pre-projection viscosity. Its support, marker count and ordering can change. The optional [sharp wall](SURFACE.md) instead replaces affected incoming populations, recomputes collision and viscosity at those sites, and excludes solid sites. It keeps mesh connectivity fixed. The two treatments have distinct force, work and mass conventions.

## Collision and SGS closure

The direction set contains rest, six axis directions and twelve face diagonals. Their weights are $1/3$, $1/18$ and $1/36$, respectively. The post-stream populations give $r=\sum_i f_i$ and $r u=\sum_i e_i f_i$. For $Q_i=e_i e_i^\mathsf{T}-I/3$ use

$$
f_i^{eq}=w_i r\left[1+3 e_i\cdot u+\tfrac92 Q_i:(u u^\mathsf{T})\right].
$$

Let $P$ denote the deviatoric part of $\sum_i (f_i-f_i^{eq})e_i e_i^\mathsf{T}$. The default second-order update (`collision="regularized"`) is

$$
f_i^*=f_i^{eq}+\tfrac92 w_i(1-1/\tau)Q_i:P.
$$

The update uses the second-moment projection of [Latt and Chopard](https://arxiv.org/abs/physics/0506157). On a uniform lattice the default fully relaxes the trace at each collision, providing bulk damping independently of the shear relaxation. [Sealed chambers](CAVITY.md#free-pressure-oscillation-in-a-sphere) may select a different trace relaxation time. Higher kinetic moments are discarded. This introduces numerical dissipation, especially at short wavelengths.

For the grid-filtered [Smagorinsky model in lattice Boltzmann form](https://arxiv.org/abs/comp-gas/9401004), use filter width $h$ and $\nu_t=(C_s h)^2|S|$ in physical units. In lattice units $|S|=3\sqrt{2P:P}/(2r\tau)$. With $\tau_0=1/2+3\nu\Delta t/h^2$, solving the scalar quadratic gives

$$
\tau=\tfrac12\left(\tau_0+\sqrt{\tau_0^2+18C_s^2\sqrt{2P:P}/r}\right),
\qquad
\nu_t=\frac{h^2}{3\Delta t}(\tau-\tau_0).
$$

Here $C_s$ is the input `cs`. Smagorinsky derives local viscosity from the instantaneous stress. With this default closure, `cs=0` leaves molecular viscosity and the scheme's own numerical dissipation. Alternatively, `sgs="wale", cs=0, cw=0.5` selects [wall-adapting local eddy viscosity](WALE.md) from a spatial derivative of the streamed velocity. Both closures use a fixed coefficient. Neither supplies a wall stress model.

### Recursive regularization

The optional `collision="recursive"` adapts the third-order recurrence of [Malaspinas](https://arxiv.org/abs/1505.06900) and [Coreixas et al.](https://arxiv.org/abs/1704.04413) to the independent moments of D3Q19. Keep the same trace relaxation, shear stress $\Pi=(1-1/\tau)P$ and SGS model. For each ordered pair of distinct coordinates $a,b$ use

$$
F_{abb}=r u_a u_b^2+u_a\Pi_{bb}+2u_b\Pi_{ab},
\qquad
\sum_i e_{ia}e_{ib}^2 f_i^*=r u_a/3+F_{abb}.
$$

There is no summation over $a,b$. For signs $s_a,s_b\in\{-1,+1\}$, add $(s_a F_{abb}+s_b F_{baa})/4$ to each diagonal population with nonzero components $(s_a,s_b)$ on axes $a,b$. Apply this once for each unordered pair of axes. Add $-s_a(F_{abb}+F_{acc})/2$ to the axis population with sole nonzero component $s_a$, where $b,c$ are the two remaining coordinates. Both corrections are odd under velocity reversal, so mass and even moments stay fixed. The axis corrections cancel the change in momentum from the diagonal corrections.

These six terms exhaust the independent third moments. Every direction has $e_{ia}^3=e_{ia}$ and $e_{ix}e_{iy}e_{iz}=0$. Initialization uses $\Pi=0$. The [population implementation](lattice.h) also updates the six terms at the inlet, outlet and immersed projection using the new density and velocity with the original retained stress. No additional time step, viscosity floor or spatial filter is used.

The two models can differ markedly in their treatment of waves with only a few grid points per wavelength. The [linear stability analysis by Wissocq et al.](https://arxiv.org/abs/2006.07353) discusses directional damping in two dimensions. The [ASTRA comparison](STABILITY.md) measures growth and damping on this three-dimensional lattice, including cases where some perturbations grow even with the recursive option.

## Boundary conditions

Open x boundaries use [non-equilibrium extrapolation](https://doi.org/10.1088/1009-1963/11/4/310) applied to the post-collision state of the immediate interior neighbour. The inlet takes its density and imposes the velocity command. The outlet takes its velocity and sets $r=1$. The untreated transverse directions are periodic. Open boundaries may reflect waves, particularly near a moving structure or when vortices intersect the exit. The inlet command at step $k$ with ramp length $N>0$ is

$$
U(k)=\frac{1-\cos(\pi \min(k/N,1))}{2}
\bigl(U_\infty+\hat z\, A\sin(2\pi f k\Delta t)\bigr).
$$

With no ramp the multiplier is one. The gust term becomes zero after the requested number of whole cycles. Cases with no cutoff keep the sinusoid active. Use a positive frequency below the sampling Nyquist limit and verify temporal resolution separately.

### Radiation outlet

The optional radiation mode keeps the velocity inlet and replaces the fixed-pressure exit. The [implementation](radiation.h) adapts the isothermal characteristics of [Izquierdo and Fueyo](https://doi.org/10.1103/PhysRevE.78.046707) and the transverse corrections of [Wissocq et al., equations 22–30](https://arxiv.org/pdf/1701.07734#page=5). The split discretization, length scale and population reconstruction below are specific to ASTRA.

Here all quantities use lattice units. Let $a=1/\sqrt{3}$, $q=a\log r$, $u$ be the x speed, $V=(v,w)$ and $R_\pm=u\pm q$. Inviscid normal wave speeds are $u\pm a$ and $u$ for tangential velocity. The outgoing acoustic wave at the boundary b uses the committed state one interval inside, i. The incoming characteristic only restores the target pressure weakly in the normal step. With $M=U_{\infty,x}/a$, $L=n_x-1$ and $K=0.25(1-M^2)a/L$, use

$$
\delta R_+=(u_b+a)(R_{+,i}-R_{+,b}),\qquad
\delta R_-=K a(r_b-1)/r_b,\qquad
\delta V=\max(u_b,0)(V_i-V_b).
$$

The coefficient 0.25 sets the inverse pressure relaxation rate to about four acoustic crossing times at low Mach number. It is the same for every run. Positive pressure raises the incoming invariant, reducing density and raising normal velocity. This permits an acoustic wave to leave without forcing zero pressure at each time step. Very low frequencies still reflect. Normal transport of tangential velocity stops at local reversal. This approximation supplies no exterior data for sustained backflow.

Invert the two invariants for $u,q$. On the periodic outlet plane, take two transverse half steps, each with right-hand sides

$$
T_+=-V\cdot\nabla_t R_+-a\nabla_t\cdot V,\qquad
T_-=M(-V\cdot\nabla_t R_-+a\nabla_t\cdot V),\qquad
T_V=-V\cdot\nabla_t V-a\nabla_t q.
$$

Each transverse direction uses local first-order characteristic upwinding of the acoustic pair and of the two advected velocities. The incoming normal correction retains a Mach fraction of its transverse increment. The two half steps limit the combined tangential Courant number. This treatment includes numerical diffusion. At the new time, reconstruct density as $\exp(q/a)$ and use the adjacent interior regularized non-equilibrium populations with the new boundary equilibrium. The two temporary planes hold no history. Retrying a wall trial keeps the same outlet predictor. Rollback and restart reconstruct it from the committed populations.

Check probe histories, pressure drift and sensitivity to outlet position. A rapid inlet ramp can still compress the domain before it equilibrates. The [outlet comparisons](VALIDATION.md#radiation-outlet) quantify residual reflections.

### Channel boundaries

The optional plane channel has width periodic in y, height $H=n_z h$, and fixed walls at $z_0-h/2$ and $z_0+(n_z-1/2)h$. At interior x planes, any link that would stream through either z wall is reflected halfway. For a missing incoming population $i$ at site $x$, use the old post-collision $f_{\bar i}^{*}(x)$, where $e_{\bar i}=-e_i$. This reverses every component of the discrete velocity, including tangential components of diagonal links. The inlet and outlet planes use the same non-equilibrium reconstruction as open flow, including corner sites.

For $\eta_k=(k+1/2)/n_z$ the channel inlet x speed is $6U_m\eta_k(1-\eta_k)$ times the ramp factor. $U_m$ is the exact cross-sectional mean of the continuous parabola. Its arithmetic mean over sites is $U_m(1+1/(2n_z^2))$ before ramping. No discrete flux rescaling is applied. Both transverse inlet components are zero. Fixed walls and a pressure outlet do not enforce incompressibility. Check pressure gradients, density variation and domain sensitivity for each case.

## Immersed projection

This section describes the diffuse marker method in `trial`. See [cut links and load transfer](SURFACE.md#cut-links-and-load-transfer) for `trial_surface`.

The method combines regularized spreading and interpolation following [Uhlmann](https://arxiv.org/abs/1809.08170) with repeated forcing as in [Breugem](https://doi.org/10.1016/j.jcp.2012.02.026). The row scaling and split collision/projection here are specific to this implementation.

For the default `marker_kernel="roma"`, let $s\in[-0.5,0.5]$ be displacement from the nearest site along one axis. The [Roma, Peskin and Berger kernel](https://doi.org/10.1006/jcph.1999.6293) has centre weight $(1+\sqrt{1-3s^2})/3$ and neighbouring weights $(1-w_0\pm s)/2$. The tensor product gives the interpolation matrix $J$ with 27 entries per marker.

With `marker_kernel="linear"`, a coordinate $j+r$ in grid intervals with $j=\lfloor x\rfloor$ and $0\le r<1$ has weights $1-r$ and $r$ on $j$ and $j+1$. This is the piecewise-linear hat $\max(1-|x|,0)$ in each axis. The trilinear stencil has up to eight entries. Skip zero weights, combine a homogeneous span into one site and wrap periodic indices after finding the fraction. For each choice the rows of $J$ sum to one and reproduce linear position before periodic wrapping. Impulses spread with $J^\mathsf{T}$. This preserves total impulse and, for unwrapped supports, angular impulse. Work is consistent since $u^\mathsf{T}J^\mathsf{T}I=(Ju)^\mathsf{T}I$.

With `marker_kernel="bao5"` the [five-point construction of Bao, Kaiser, Kaye and Peskin, section 2.1](https://arxiv.org/pdf/1505.07529#page=4) uses $K=(38-\sqrt{69})/60$. In one dimension the marker lies at $r$ relative to its nearest site. The moments of weights $w_j$, for $-2\le j\le2$, satisfy

$$
\sum_j w_j (j-r)^m=(1,0,K,0)_m,\qquad m=0,1,2,3.
$$

Solve the four moment equations by taking $t=w_0$ as the free weight. With $B=r^2+K$ and $D=r^3+3Kr$, the inner and outer pairs have sums $(4-B-4t)/3$ and $(B-1+t)/3$. Their positive-side minus negative-side differences are $(4r-D)/3$ and $(D-r)/6$. Use the larger root of the quadratic that makes $ \sum_j w_j^2 $ equal to $2[u^2+(1/2-u)^2]$, where $u=(9-4K)/16$ is the weight at half a cell. The implementation clips roundoff below zero at the ends of the stencil and obtains the central weight from the sum. The same tensor-product weights are used in both directions of transfer. A single span plane gets unit total weight.

The compact and wide marker buffers allocate on demand. A default or linear calculation continues to use space for 27 entries per marker. The five-point rule uses space for 125. In periodic directions narrower than the stencil, several entries can act on the same site. The moment identities apply to the unwrapped stencil. Unlike a continuum convolution, the interaction between two different locations still depends on grid position.

Let $a$ be the vector of positive marker areas divided by $h^2$, $R$ the diagonal matrix of predictor density and $b$ the wall velocity. In lattice units, each pass starts from the current fluid velocity $u$ and applies

$$
M=JR^{-1}J^\mathsf{T},\qquad
\delta I=\operatorname{diag}\!\left(\frac{a}{Ma}\right)(b-Ju),\qquad
u\leftarrow u+R^{-1}J^\mathsf{T}\delta I.
$$

Division is componentwise. $Ma$ is formed through spreading then gathering, with no dense system. The scaling accounts for local overlap. It removes a uniform slip exactly in one pass on a translationally invariant plane. Correlated marker constraints can converge slowly. Overlapping opposite faces, insufficiently sampled surfaces and large imposed velocity gradients require resolution checks. Measure residual wall slip separately from the external FSI residual.

For a uniform predictor and a periodic plane of markers one interval apart, the single-pass force per marker in SI units is

$$
F=-\frac{\rho h^3}{\Delta t}\frac{v_{\rm wall}-u_{\rm predictor}}{\sum_i w_i^2}.
$$

The tangential weights sum to one over the plane. Only the normal weights $w_i$ remain in the denominator. Roma gives $1/2$ for every offset. The linear rule gives $(1-r)^2+r^2$, hence the response at half-cell offset is twice that at alignment. At alignment the normal gather is an exact site sample. At half a cell the two rules coincide in that direction. The linear rule is continuous with changes of slope at grid lines, so motion across them can modulate forces even when interpolation slip is negligible. The sum-of-squares criterion and translation sensitivity are discussed by [Bao et al.](https://arxiv.org/abs/1505.07529) See the [planar offset comparisons](VALIDATION.md#marker-alignment).

To see the energy sign, let $D=\operatorname{diag}(a/(Ma))$. For a scalar marker vector $v$ the symmetry and nonnegative entries of $M$ imply

$$
v^\mathsf{T}(D^{-1}-M)v
=\tfrac12\sum_{ij}M_{ij}a_i a_j(v_i/a_i-v_j/a_j)^2\geq 0.
$$

Apply this identity to each spatial component of $\delta I$. In one correction pass the combined fluid kinetic energy change and reaction work at the proposed wall velocity is $-\delta I^\mathsf{T}(D^{-1}-M/2)\delta I\leq 0$. This statement concerns the projection alone. The complete fluid step also includes collision, transport and any open boundaries.

The projected populations receive the difference of second-order equilibria at the new and predictor velocities with density held fixed. The recursive option also updates the six mixed third moments as described above. This leaves the retained non-equilibrium stress unchanged and transfers the projected impulse to the next streaming step. The physical reaction on marker $j$ is

$$
F_j=-\rho_0\frac{h^4}{\Delta t^2}\sum_{\rm passes}\delta I_j.
$$

This sign is **fluid acting on solid**. The force includes pressure and viscous effects together and has units N. The projection's work diagnostic uses the supplied endpoint velocity, $\Delta t\sum_j F_j\cdot b_j$ with physical velocities. The fluid diagnostic measures the change of kinetic energy in touched sites caused only by this correction. The wall projection is dissipative. Its kinetic energy change and endpoint work need not cancel. Time integration of the structural work needs its own consistent quadrature.

A closed diffuse body still contains numerical fluid. For a solid accelerating with enclosed co-moving fluid, a leading approximation moves the enclosed inertia to the mass matrix by using effective density $\rho_s-\rho_0$ and keeping dry stiffness. The controller must decide whether that approximation applies and how to treat damping. In general the correction involves the time derivative of interior fluid momentum. The library returns the raw reaction and makes no automatic volume correction. A thin separating wall in one continuous lattice is also subject to finite slip and possible leakage. Independent interior and exterior domains require separate fluid states and a controller that applies each load exactly once. Use dry inertia for a sharp body. The [sealed chamber formulation](CAVITY.md) advances an independent sharp interior with its own volume correction, pressure and wall shear.

## Failure limits and interpretation

The input guard bounds peak inlet speed to 0.1 lattice units. The live state guard requires $0.5<r<1.5$, $|u|<0.2$ in lattice units and $P:P<1$ on collision. These are numerical failure limits. They are deliberately wider than the range usually appropriate for a low-Mach study. Use pressure and force histories, density departures, local Mach, SGS viscosity, flow resolution, boundary distances, slip and conservation checks to establish a useful range. Repeat with spatial and temporal refinement. Grid adequacy for a particular wing or flutter speed cannot be inferred from a single coarse simulation.
