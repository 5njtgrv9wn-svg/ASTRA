# Viscous flow inside a closed moving wall

Use one `Flow` per sealed fluid. A flexible wall can transmit pressure and shear between an exterior stream and several cavities even when their densities, viscosities, spacings and reference pressures differ. Keep all grids on the same physical clock. A separate controller supplies each displaced boundary, adds its reaction to the structure once, repeats the step until all interface residuals converge, and commits the grids together.

## Minimal example

Run from `les/` after `make`. This example contracts a sealed air volume by 1 µm at each face along x.

```python
import numpy as np
from astra_les import Flow
from surface_study import box

x, t = box([0.0045]*3, [0.0195]*3)
dx, speed = 0.001, 343.0
dt = dx / (np.sqrt(3.0) * speed)
with Flow((25,)*3, dx, dt, rho=1.2, nu=1.5e-5,
          boundary="periodic", collision="recursive", cs=0.0) as gas:
    gas.set_surface(x, t, interior=True)
    y = x.copy()
    y[:, 0] -= np.sign(x[:, 0] - 0.012) * 1.e-6
    force = gas.trial_surface(y, (y - x) / dt)
    gas.commit()
    active = ~gas.solid_mask()
    print(gas.diagnostics()["fluid_volume"], gas.fields()["pressure"][active].mean())
```

Use a watertight, consistently **outward** triangle mesh in metres, as for [exterior mode](SURFACE.md). The normals in this input point from the enclosed fluid towards the wall. A positive gauge pressure pushes the wall out. Reversing the input triangles a second time is an error. Both calls return N on the wall at the supplied vertices. With uniform pressure $p$ the virtual work equals $p\,\delta V$ inside and $-p\,\delta V$ outside. Use a common pressure datum on both sides, including any deliberate preload. To initialize a gauge offset $p_0$, call `initialize` before attaching the surface, with a density field $\rho_0+p_0/a^2$. Here $a=h/(\sqrt{3}\Delta t)$ is the isothermal lattice sound speed. Changing this ratio changes the modeled compressibility.

### Geometric and physical limits

* Only `Flow` on a uniform 3-D grid supports `interior=True`. A periodic background supplies padding. All exterior sites are excluded and carry no fluid. Leave at least 2.5 intervals to every outside site plane for the entire trajectory and keep each motion increment below half a cell per axis. Check lattice speed and density limits in [METHOD.md](METHOD.md).
* One closed, edge-connected surface must bound one connected lattice fluid. The geometry checks include a vertex fan test and a flood fill along unobstructed D3Q19 links at each changed geometry. A passage may disappear even on a connected physical mesh. Refine to resolve it. Separate independent chambers need separate objects and mass balances. Inspect input surfaces for self-intersection and check wall clearance throughout motion.
* This path has no ports, through-flow connections, heat equation, cavitation model or moving-contact treatment. Low-Mach, small density variations are essential. A subgrid model does not establish wall resolution. The verification cases below use molecular viscosity and do not validate turbulent cavity flow.
* `solid_mask()` marks **inactive** sites. `fluid_volume` is the actual triangle volume, `solid_volume` the remaining padded box volume. Exclude inactive samples from all pressure, kinetic energy and mass integrations. `surface_mesh()` copies the last committed positions and input triangles. Version 6 restarts preserve the volume rule and the selected relaxation time along with the orientation, geometry, density datum and reflection history. A version 5 restart continues with the earlier reference rule. Exterior and diffuse restart formats are unchanged.

## Mass, force and work

ASTRA reverses the triangles internally so that the same [cut-link treatment](SURFACE.md) acts into the fluid on either side. The default `interior_mass="volume"` uses the actual volume $V$ inside the wall and the arithmetic mean of density on the $N$ active sites. With spacing $h$, it conserves

$$
M = V\bar{\rho},\qquad \bar{\rho}=\frac{1}{N}\sum_{i\in A}\rho_i.
$$

For a step from $(N,V)$ to $(N',V')$ the target density sum is $\bar{\rho}N'V/V'$. Start the provisional balance with $\bar{\rho} N'(V'-V)/V'$. Add the density changes from streaming and the excess above $\bar{\rho}$ for exposed sites, and subtract that excess for covered sites. Remove the resulting imbalance uniformly from the rest populations at cut sites. This approach avoids subtracting two nearly equal total masses. It integrates constant density exactly and uses equal weights for fluctuations. It does not resolve individual cut volumes.

`wall_mass_error` and `wall_mass_correction` report the raw population imbalance and removal with nominal weight $h^3$. Multiply by $V'/(N'h^3)$ for the corresponding change in the volume-weighted mass. Check both the size of this intervention and the residual. The momentum and work diagnostics retain the lattice mass scale.

For comparisons and version 5 restarts, `interior_mass="reference"` uses initial mean density $\rho_*$ and preserves

$$
 M_*=\rho_* V + h^3\sum_{i\in A}(\rho_i-\rho_*) .
$$

This earlier rule uses $+\rho_*(V'-V)$ and whole-cell weights for density fluctuations. Both corrections are global and carry zero linear and angular impulse.

The spatially uniform part of the **committed** gauge pressure is integrated on the triangles with one third of each face contribution at each vertex. The cut-link forces carry the remaining variation. Compression changes this mean pressure in either scheme. The transfer uses the same barycentric weights for velocity and force. For momentum $P=h^3\sum_{i\in A}\rho_i u_i$ the impulse check is

$$
 P^{n+1}-P^n+\Delta t\sum_j F_j-I_\text{transport}=0 .
$$

`wall_transport_impulse` reports the control-volume correction. It must not be applied again to the structure. `ib_body_work` uses endpoint wall velocities. A structural integrator using time-centred forces has a different work quadrature. Monitor both.

## Independent checks

From the repository root run `make -C les check PYTHON=python` and `make -C les cavity PYTHON=python OUT=../runs/inside` with a fresh output directory. The [study](cavity_study.py) requires only NumPy and ASTRA. The [record](results/cavity.json) includes sampled histories and the signed errors.

### Azimuthal decay in a cylinder

For radius $R=0.02$ m, height $H=0.04$ m, $\rho=1000$ kg/m³ and $\nu=10^{-4}$ m²/s, prescribe a small azimuthal velocity. The linear no-slip Stokes solution in a stationary capped cylinder is

$$
 u_\theta=U J_1(\alpha r/R)\sin(\pi z/H)\exp(-\lambda t),
 \qquad \lambda=\nu[(\alpha/R)^2+(\pi/H)^2].
$$

The radial operator $\partial_{rr}+r^{-1}\partial_r-r^{-2}$ gives the order-one [Bessel equation](https://dlmf.nist.gov/10.2). Its [first positive zero](https://dlmf.nist.gov/10.21) is $\alpha=3.8317059702$. Integrating the initial angular momentum with the [Bessel recurrence](https://dlmf.nist.gov/10.6) gives $L_0=4\rho UHR^3J_2(\alpha)/\alpha$. The exact angular impulse on the wall at $t$ is $L_0(1-\exp(-\lambda t))$. The code measures it directly from the nodal torques about the cylinder axis.

Use $U=0.0002$ m/s, $UR/\nu=0.04$, $n=R/h$, $8n$ polygon sides and $\Delta t=0.08h^2/\nu$. Run for two decay times. Regress the logarithm of the projection onto the initial velocity after half a decay time. The reference rate is 4.287343 s⁻¹. The velocity norm includes all three components on the active sites. The torque comparison includes the initial spatial quadrature error.

| Cells per radius | Measured rate, s⁻¹ | Rate error | Final velocity L² error | Torque impulse error |
|---:|---:|---:|---:|---:|
| 6 | 4.3187 | 0.732% | 4.081% | 1.374% |
| 8 | 4.3061 | 0.437% | 2.446% | 0.753% |
| 12 | 4.2923 | 0.117% | 0.943% | 0.244% |
| 16 | 4.2912 | 0.091% | 0.593% | 0.184% |
| 24 | 4.2884 | 0.026% | 0.237% | 0.057% |

The full solver retains nonlinear inertia. Halving $U$ at $n=8$ changed the relative rate error by less than $4\times10^{-8}$. Sampled angular momentum plus wall impulse closed within $6.3\times10^{-14}$ of the discrete initial momentum on these grids.

### Compression and translation

For a unit cube starting at zero gauge pressure the uniform isothermal prediction is $p/B=(1-\epsilon)^{-3}-1$ after shrinking each side by a fraction $\epsilon$, with $B=\rho_0a^2$. At eight cells per side, strains of 0.002, 0.001 and 0.0005 gave absolute relative errors below $1.1\times10^{-11}$ in mean pressure and $8\times10^{-14}$ in traction at the measured pressure. The mean pressure check follows directly from the default mass quadrature. With `interior_mass="reference"` the same tests gave relative pressure errors of −0.599%, −0.300% and −0.150% after relaxation. The whole-cell excess-density integral explains the trend. With no site changes, $h^3|A|=V_0$ and the mass correction gives $p/B=1-V/V_0$. This error persists at fixed compression until the active mask or the quadrature changes.

In 80 translating steps, 60 sites became covered and 60 became exposed. With both collision laws, with and without a velocity perturbation, the largest mass, step impulse and endpoint work residuals were below $2\times10^{-17}$ kg, $4.3\times10^{-18}$ N s and $4.2\times10^{-19}$ J. These discrete balance checks do not bound pressure or shear errors in a strongly deforming flow.

### Free pressure oscillation in a sphere

A mean pressure check does not measure spatial accuracy or attenuation. [This second study](sphere_wave.py) excites a radial acoustic mode in a rigid, closed sphere of radius $R=20$ mm. The initial velocity vanishes, the pressure amplitude is $P=10$ Pa, the sound speed is $a=343$ m/s, and the density is $1.2$ kg/m³. The linear inviscid comparison follows from the [spherical Bessel equation](https://dlmf.nist.gov/10.47) and [the first two spherical functions](https://dlmf.nist.gov/10.49). With $kR=4.49340946$ the first positive root of $\tan(kR)=kR$, the zero normal velocity condition follows from [$j_0'=-j_1$](https://dlmf.nist.gov/10.51). The pressure and radial velocity are

$$
 p'=P j_0(kr)\cos(akt), \qquad
 u_r=\frac{P}{\rho_0 a}j_1(kr)\sin(akt).
$$

The reference frequency is 12,264.79 Hz. ASTRA retains molecular viscosity $1.5\times10^{-5}$ m²/s and numerical dissipation. Each sphere has $8n^2$ projected triangular faces for $n$ cells per radius. The four-cycle histories include separate projections of pressure and velocity. Fit an oscillatory pair to adjacent triples of each after the first quarter cycle. The retention factor is the fitted pressure amplitude after one reference period divided by its starting amplitude. Evaluate radial wall traction independently from the integrated forces via virtual dilation, $\sum_j x_j\cdot F_j/(3V)$. Compare it at each streaming interval's midpoint to the inviscid pressure at the spherical boundary. The RMS error below uses the analytical wall pressure amplitude as scale.

| Cells per radius | Bulk time | Pressure frequency error | Amplitude retained | Wall traction RMS error |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 1.00 | −1.608% | 64.99% | 42.69% |
| 12 | 1.00 | −0.022% | 81.16% | 25.68% |
| 24 | 1.00 | +0.015% | 89.75% | 15.11% |
| 6 | 0.51 | −2.362% | 97.88% | 25.30% |
| 12 | 0.51 | −0.240% | 99.58% | 2.98% |
| 24 | 0.51 | −0.052% | 99.80% | 0.68% |

The trace of the non-equilibrium second moment controls compressional damping independently of the retained shear part. See [Dellar, Phys. Rev. E 64, 031203](https://doi.org/10.1103/PhysRevE.64.031203) for the underlying bulk and shear distinction. On the sealed volume path an optional `bulk_tau` in `set_surface` changes the retained fraction of the isotropic stress to $1-1/\tau_b$ in both the fluid and wall collisions. The dimensionless relaxation time must satisfy $0.5<\tau_b\leq 1$. The default is 1. This parameter does not prescribe a measured damping coefficient.

At 16 cells per radius, values of 0.75 and 0.55 retained 92.34% and 98.44%, respectively. At 0.5001 the fit exceeded 100% by 0.027 percentage points. Check for spurious growth, pressure noise, wall jumps and time-step sensitivity before using lower damping. A good frequency estimate alone does not validate damping. These [wave histories](results/sphere.json) test a small disturbance at a stationary wall, without a turbulence model. They do not establish the stability of a moving wing.
