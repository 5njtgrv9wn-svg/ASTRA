# Reference data

Files marked * were converted from NASA's files on 23 Dec 2026 by `model/convert_reference.py` and
`model/convert_rae2822.py`. Fetch the originals using [the download guide](downloads/README.md).
The other stage inputs came from section 3.1 of the [original plan](../PLAN.md).
Section 12 lists the source tags. Lines starting with `#` are headers. Empty fields indicate missing values.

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

## Additional aircraft comparisons

The [CRM with horizontal tail study](../docs/crm-study.md) uses the revised NASA National Transonic Facility Test 197 data and the Fourth Drag Prediction Workshop results. The [comparison tool](../tools/crm_compare.py) reads the tunnel archives separately from the stage inputs. The study explains how to reproduce the matched-lift comparison and the differences in geometry and test conditions.

- [Forces and moments](../docs/results/crm_force_deltas.csv)
- [Wing pressure differences](../docs/results/crm_pressure_deltas.csv) and [summary](../docs/results/crm_ntf_summary.csv)

The [additional ONERA M6 analysis](../docs/m6_a606.md) uses the 271 pressure taps in `onera_m6/cp_experiment_a606.csv`. The stage 3 baseline uses the 3.06° data.
