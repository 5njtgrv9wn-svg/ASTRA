# Manufactured solution for the mean flow

Purpose: measure the order of accuracy of the solver. We choose a smooth flow, work out which source
term makes it an exact solution, add that source, and check how fast the error falls as the mesh is refined.
PLAN.md section 9 asks for an observed order of at least 1.8.

- `mms_source.py` writes `../verify/mms_generated.h` (never edit that file by hand).
- `mms_source.py --check` compares the source terms with finite differences and the C++ code with the Python code.

## Equations
Units are those of DESIGN.md. The source is the divergence of (inviscid - viscous) flux. n is the direction,
m the momentum component, S(m) the velocity gradient.

| | Compressible | Incompressible |
|---|---|---|
| continuity | rho u_n | beta u_n (source is zero: the velocity field has zero divergence) |
| momentum | rho u_n u_m + dp delta - tau | same with rho = 1 |
| energy | u_n (rho E + p) - tau u - q | none, 0 |
| viscosity | Sutherland: mu_inf T^1.5 (1 + suth) / (T + suth) | mu_inf |
| heat flux | q = mu / (Pr (gamma - 1)) grad T, with T = gamma p / rho | none |

tau = mu (du_m/dx_n + du_n/dx_m - 2/3 delta div u). The last term vanishes in the incompressible case, so
it does not matter whether the solver includes it.

**No turbulence.** The source has no eddy viscosity. Run with mu_t = 0 and k, omega frozen.

## Chosen flow
Constant plus products of sines and cosines in x, y, z with wave numbers 1.1, 0.9 and 1.3, on a box of about
unit size. The phases differ per variable so nothing is symmetric about a boundary. Compressible: speed about 0.55
of the speed of sound, 10% changes in density and pressure. Incompressible: velocity about 1. The formulas are in
`state()` of `mms_source.py`. With `two_d = true`, v = 0 and nothing depends on y, for the one-cell-thick x-z meshes.

## Use
```cpp
#include "mms_generated.h"
Prim<double>  q = mms_state<double>(x, y, z, params, two_d);   // initial and boundary values, exact answer
Flux5<double> s = mms_source<double>(x, y, z, params, two_d);  // residual = sum of outward fluxes - s * volume
Grad<double>  g = mms_grad<double>(x, y, z, params, two_d);    // to test the gradient routine on its own
```
- Fill both ghost layers with the exact state at the ghost cell centres, so the boundary conditions do not enter.
- Values at the cell centre stand for cell averages to second order, which is enough for this test.
- Meshes: `testgrids.py box --two-d --cells N N 1 --wavy 0.03` for N = 16, 32, 64; for 3-D, `--cells N N N` for N = 8, 16, 32.
- Set the limiter off (`limiter = 0`). Use a viscosity large enough for the viscous terms to matter, for example
  `mu_inf = 0.05`, and a second run with a small value for the inviscid flux.
- Order between two meshes = log2(error on the coarse one / error on the fine one), with volume-weighted L2 errors.
