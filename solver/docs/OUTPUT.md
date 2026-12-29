# Solver input and output

## Command
```
bin/cfd --case X.json --grid DIR --out DIR [--device cpu|gpu] [--precision single|double]
        [--max-iter 20000] [--cfl 1000] [--sweeps 20] [--orders 4] [--restart DIR] [--sst-a1 0.31]
bin/cfd --check-grid DIR      read and check a mesh, then stop
```
`--cfl` and `--sweeps` are upper limits; both are chosen automatically below them. The CFL limit is cut to a third when a
residual has not fallen 4 orders and stays level well above rounding; each cut counts in `cfl_backoffs`.
In 3-D the ceiling starts at 200, stays there while any residual still falls, and then goes straight to 10. `--orders` can ask for more than the
4 orders of PLAN.md section 9, never fewer. `--restart` starts from another run folder on the same mesh.
`--sst-a1` sets the stress cap of the SST model: 0.31 is standard, 0.355 is used for the transonic stages (`sst_a1` in status.json).
Exit code: 0 converged, 1 bad input, 2 bad command line, 3 stalled, 4 diverged.

Optional case keys, beyond PLAN.md 5.5: `"limiter"`: `"none"`, `"van_albada"`, `"minmod"`, `"koren"` or `"weno3"` (default: van Albada at Mach 0.6 and above); `"flux"`: `"roe"` (default), `"hllc"` or `"ausm"` (AUSM+-up), the last two for compressible cases only; turbulence model `"SA"` beside the SST ones, and `"qcr": true` in `turbulence` for the quadratic stress relation QCR2000. The command line options `--turbulence`, `--qcr`, `--flux`, `--limiter` replace what the case says;
`"farfield_vortex"`: true or false (default: on for 2-D meshes with WALL and FARFIELD and no total-pressure inflow or
pressure outflow); `"beta"`: artificial compressibility / U_inf^2 (default 4). Any other unknown key is an error.

Map-file types beyond PLAN.md 5.4: `INFLOW_TOTAL` (total pressure, total temperature and direction of the free stream),
`OUTFLOW_PRESSURE` (static pressure p_inf), `SLIP_WALL`. Collapsed edges (`POLE_DIR1`, `POLE_DIR2`) are refused.

## Definitions
U = free-stream speed, q = 0.5 rho_inf U^2, S = `reference.area`, c = `reference.chord`, D = (cos a, 0, sin a), L = (-sin a, 0, cos a).
Solver units are those of DESIGN.md.
- `cd` = F.D/(q S), `cl` = F.L/(q S), `cy` = Fy/(q S), F = pressure + friction force of the air on the WALL patches.
  Pressure force uses p - p_inf, so an open wall (half model) has no contribution from p_inf. For a half model S is the half area.
- `cm` = My/(q S c) about `moment_center`, positive nose up.
- `cp` = (p - p_inf)/q; the wall pressure is that of the first cell.
- `cf` = |wall shear stress|/q, negative where the stress points against D.
- `yplus` = u_tau d rho_w/mu_w with d = distance of the first **cell centre**.

## status.json
| Key | Meaning |
|---|---|
| `status` | `running`, `converged`, `stalled`, `diverged` |
| `reason` | one sentence |
| `iterations`, `time_seconds` | wall time of the iterations and output, without mesh reading |
| `equations`, `turbulence`, `precision`, `device`, `commit`, `cells`, `blocks`, `flux`, `limiter`, `qcr`, `farfield_vortex`, `beta` | what was run; `commit` is that of the build, and does not show uncommitted changes |
| `alpha_deg`, `vortex_cl` | present angle; lift used by the far-field vortex |
| `cfl`, `cfl_backoffs`, `limited_updates` | present CFL; number of reductions after a residual jump or a non-finite update; cell updates cut for robustness, summed over all iterations |
| `residual`, `residual_reference` | last and largest value so far of each residual norm |
| `residual_roundoff_estimate` | the same norms as rounding alone would make them (null until needed) |

`converged` needs all of this:
1. over the last 1000 iterations CL changed by less than 0.001 and CD by less than 0.00005;
2. with `target_cl`, |CL - target| within the tolerance;
3. every residual is at least 4 orders below its largest value; **or**, in single precision only, each residual that is not
   has been flat for 1000 iterations (means of the two halves within 25%) and is below 10 times its rounding estimate.

`stalled`: the iteration limit came first. `diverged`: a value is not finite after 12 CFL reductions, or a force coefficient passed 1000.
A killed run keeps `running`. The file is rewritten every 200 iterations.

## history.csv
One line per iteration, for the state **before** that iteration's update:
`iter,res_rho,res_mom,res_energy,res_k,res_omega,cl,cd,cd_pressure,cd_friction,cm,alpha`.
Residual = root mean square over all cells of (sum of outward fluxes - source x volume)/volume, in solver units, not normalized.
`res_mom` sums the squares of the three components. Incompressible: `res_rho` is beta div(u) and `res_energy` is 0. `alpha` in degrees.

## forces.json
`alpha_deg`, `status`, `total` and `walls`: {name: ...}, each with `cl, cd, cd_pressure, cd_friction, cy, cm`. WALL lines with the same name are added.

## surface.csv
`wall_name,x,y,z,cp,cf,yplus` in map order, at the projection of each first cell centre onto its wall face plane. For a skewed cell this can differ from the mean of the four corners. A [wall viewer](../../docs/reproduce.md#inspect-the-wall-mesh-and-solutions) checks these positions against the grid and displays the samples on their respective quadrilaterals.

## fields.bin, fields.json
float32, little-endian, interior cells only. Order: variable, block, k, j, i, with i fastest.
The solver also writes a state about every 15 minutes. Use `--restart` with the saved run and a new output directory. The iteration counter starts at 1 again. Reusing the original output directory replaces its history.

The eight arrays are rho, u, v, w, dp = p - p_inf, k, omega and mut, in the units recorded in `fields.json`.
Value of variable n in cell (i,j,k) of block b: `n*cells + offset[b] + i + ni*(j + nj*k)`.

A restart reads the first seven arrays. The eighth, eddy viscosity, is derived from the current state and gradients. For SSTm the CPU recomputes this quantity on the host and the GPU uses the Metal value. A single-record run with `--restart DIR --max-iter 1` writes the evaluation before any update. Its iteration-limit exit code is 3. Use this to compare output on two devices with the same input state. See the [restart comparison](../../tools/restart_fields.py).

## sensor.bin
float32 per cell, order of one variable of fields.bin. Sum over the index directions of
max |change of p|/q + max |change of velocity|/U between the cell and its two neighbours (boundary ghosts left out).
It is a change per cell, so equal values mean equally well resolved.
