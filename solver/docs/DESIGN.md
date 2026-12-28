# Solver design

The algorithms below use the conventions in [the numerical plan](../../PLAN.md), sections 4, 5, 7 and 9.

## Units
| | Compressible (Mach >= 0.3, or forced) | Incompressible (Mach < 0.3) |
|---|---|---|
| density | rho_inf = 1 | rho = 1 |
| velocity | speed of sound a_inf = 1, so free-stream speed = Mach | free-stream speed = 1 |
| pressure | p_inf = 1/gamma; stored dp = p - p_inf | stored dp = p - p_inf |
| temperature | T = gamma p / rho, T_inf = 1 | not used |
| viscosity | mu_inf = Mach * L / Re | mu = L / Re, constant |
| k_inf | k_over_a2 | k_over_a2 / Mach^2 |
| omega_inf | rho k_inf / (mut_over_mu * mu_inf) | same formula |
L = `reynolds_length`. Free-stream direction (cos a, 0, sin a). Lift along (-sin a, 0, cos a).
Coefficients use 0.5 rho_inf U_inf^2, `reference.area`, `reference.chord`; CM is positive nose up about `moment_center`.
Total energy: rho E = p/(gamma-1) + 0.5 rho |u|^2 (SSTm: k is left out of the mean-flow equations).

## Storage
- 2 ghost layers on all six sides of every block. All blocks sit one after another in one buffer.
- Cell (i,j,k), interior from 0: `offset[b] + (i+2) + (ni+4)*((j+2) + (nj+4)*(k+2))`, ni.. in cells.
- One array per variable, 7 of them, in the order of `Prim`.
- Face area vectors point toward increasing index and are not normalized. The i-face (i,j,k) lies between cells i-1 and i.
- 2-D cases have nk = 1: skip the k-direction fluxes and hold v = 0.
- Metrics in double, then cast. Residual = sum of outward fluxes minus source * volume. Pressure force uses dp, and uniform flow must give zero residual to round-off.

## Implicit step
Local pseudo-time step. Update solved in primitive variables of `Prim`, per j-line (normal to the wall) with block-tridiagonal 5x5 elimination; i and k neighbours lagged (Jacobi or red-black between lines). Convective part from the first-order Roe Jacobians, thin-layer viscous part added. k and omega: scalar tridiagonal per j-line, destruction implicit, values kept positive. Same algorithm on CPU and GPU, so they can be compared step by step.

## Folder split
| Folder | Content |
|---|---|
| physics/ | point functions shared by CPU and GPU; no loops over cells |
| core/ | mesh and case reading, metrics, wall distance, boundary conditions, CPU loops, output, `main` |
| metal/ | GPU loops, run-time compilation of embedded source |
| tools/ | test-mesh writer, plots, reports; Python 3.9 standard library only |
| verify/ | tests; `make check` runs all in about a minute |

Build: GNU Make 3.81, `clang++ -std=c++20 -O3`, no fast-math in core/ or verify/ (it breaks NaN checks). CPU threads: `dispatch_apply`. Output binary `solver/bin/cfd`.

## Checked against sources
- Artificial compressibility `dp/dtau + beta div u = 0`; upwinding from the eigenvalues of the flux Jacobian; eigenvalue smoothing with a small parameter (0.01 in their work); best beta depends on Reynolds number and mesh and was found by numerical tests: Rogers and Kwak, NASA report 19910006492, sections 2.4, 3 and 7.1.
- NASA flat plate: Mach 0.2, Re 5 million per unit length, plate from x = 0 to 2, SST-Vm, k = 9e-9 a^2, mu_t/mu = 0.009, meshes 35x25 to 545x385 points with the finest first spacing 5e-7: TMR pages `flatplate`, `flatplate_grids`, `flatplate_sst`.

## Other schemes and the SA model
- Fluxes (`physics/schemes.h`): HLLC and AUSM+-up beside Roe. Only the residual changes; the implicit matrices stay Roe's.
- Limiters (`physics/reconstruct.h`): minmod, Koren, WENO3-Z beside van Albada.
- Spalart-Allmaras (`physics/sa.h`): standard form with ft2 and the limited S-tilde of the NASA TMR page, free stream nu-tilde = 3 nu. nu-tilde is stored where k is; omega is a constant 1 and unused.
- `make check-shock`: Sod's shock tube against its exact solution for all 15 combinations. With a limiter the shock sits within half a cell and no value leaves the exact range by more than 2% of the jump; without one the overshoot is about 17%.

## Memory
A GPU run shares the host's state and geometry arrays instead of copying them, and frees the mesh points and double-precision metrics. Measured: 9.3 GB for 14.9 million cells in 4 blocks, 16 GB before.
