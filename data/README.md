# Reference data

Files marked * were converted from NASA's files on 23 Dec 2026 by `model/convert_reference.py` and
`model/convert_rae2822.py`; fetch the originals using [the download guide](downloads/README.md). The others were copied from PLAN.md section 3.1.
Source tags are those of PLAN.md section 12. Lines starting with `#` are header lines; an empty field means no value.

## Present

| File | Content | Source |
|---|---|---|
| `flat_plate/cf_cfl3d_sstv.csv`, `cd_cfl3d_sstv.csv` | Cf at x = 0.97 and drag on five meshes, SST-Vm | S1, read by the solver team, not double-checked |
| `naca0012/forces_cfl3d_sst.csv` * | CL, CD at 0, 10, 15 degrees | S2 |
| `naca0012/cp_cfl3d_sst.csv`, `cf_cfl3d_sst.csv` * | surface pressure, upper-surface friction | S2 |
| `naca0012/forces_ladson_80grit.csv` * | measured CL, CD, tripped | S2 |
| `naca0012/cp_gregory.csv` * | measured pressure, upper surface, Re 2.88 million | S2 |
| `naca0012/cp_ladson.csv` * | measured pressure at Mach 0.3 | S2 |
| `rae2822/coordinates.csv` * | measured ordinates, 65 points a side | S4 |
| `rae2822/cp_experiment.csv` * | measured pressure | S4, study 4 |
| `rae2822/integrated_values.csv` | CL from our integration of measured pressures (estimate), shock range, WIND CL and CD | S4 |
| `onera_m6/cp_experiment_a306.csv`, `_a606.csv` * | measured pressure at 7 stations, 3.06 and 6.06 degrees | S5 |
| `onera_m6/cp_cf_cfl3d_sa.csv` * | computed pressure and friction at 7 stations, four meshes, SA-neg | S5 |
| `onera_m6/forces_cfl3d_sa.csv` | CL, CD on three meshes, Spalart-Allmaras | S5 |
| `crm_wb/dpw5_medians.csv` | workshop median angle, CD, CM on four meshes | S6 |

## Missing

| Item | Will come from | Needed for |
|---|---|---|
| CRM wind-tunnel data | S7, tunnel results page | pressure and force comparison |
| Reference data for the CRM with tail | to be located (PLAN.md section 3) | stage 4b; none is listed in `cases/crm_wbt.json` |
