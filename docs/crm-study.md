# CRM wing, body and horizontal tail at zero tail incidence

The largest SSTm calculation predicts **286.38 drag counts**. That is 12.38 counts above the Fourth Drag Prediction Workshop (DPW-IV) medium-grid median and 18.28 above the revised NASA National Transonic Facility (NTF) repeat mean. The tunnel model had a support, transition trips and a different loaded wing shape. The comparison quantifies the discrepancies without assigning them to solver error. It adds no pass criterion to stage 4b.

## What matches

ASTRA's `cases/crm_wbt.json` and the workshop's Case 1a use the [DPW-IV CRM geometry](https://commonresearchmodel.larc.nasa.gov/geometry/iges-files/) with horizontal tail at 0°, without nacelles, pylons or vertical tail. The source is `DPW4_wbt_ihp0_v03`. The operating point is Mach 0.85, chord Reynolds number 5 million and lift coefficient 0.500 ± 0.001. Angle of attack is adjusted to achieve lift. Both CFD setups assume turbulent flow. The full reference area is 594,720 in² and the chord is 275.80 in. ASTRA divides lengths by that chord, uses half the area for the half model and preserves the pitch reference x = 1325.90 in, z = 177.95 in. [DPW-IV summary, §§II–III](https://ntrs.nasa.gov/api/citations/20100025833/downloads/20100025833.pdf#page=4)

One count equals 0.0001 in drag coefficient. Differences below are ASTRA minus the named reference. The display grid has 14.25 million cells.

| Display run | Drag, counts | Δ vs DPW-IV medium | Δ vs NTF | Pitch coefficient | Angle of attack | Wing pressure RMS difference vs NTF |
|---|---:|---:|---:|---:|---:|---:|
| SSTm, a₁ = 0.355, van Albada | 286.38 | +12.38 | +18.28 | −0.04146 | 2.288° | 0.08846 |
| SA, WENO3 | 280.74 | +6.74 | +12.64 | −0.04020 | 2.322° | 0.08831 |
| SA + QCR, WENO3 | 282.34 | +8.34 | +14.24 | −0.03833 | 2.360° | 0.08696 |

## Free-air CFD context

Morrison's 21 core submissions had coarse, medium and fine drag medians of 279, 274 and 272 counts. The respective estimates of between-solution spread were 8.8, 6.1 and 6.1 counts. Medium solutions covered 9.9–21.3 million solution points, fine 25.7–58.1 million. The display case falls in the medium size range by count alone. The three smaller ASTRA grids contain 2.46–4.94 million cells. Grid distributions, discretizations and solution points per cell vary. [DPW-IV statistical analysis, Tables 1–4](https://ntrs.nasa.gov/api/citations/20100025032/downloads/20100025032.pdf#page=7)

A separate extrapolation across workshop submissions yielded **270.1 counts**, pitching moment −0.04025 and incidence 2.340°, with standard deviations of 8.1 counts, 0.01612 and 0.097°. The SSTm display run differs by +16.28 counts, −0.00121 and −0.052° respectively. The scatter reflects differences across codes and configurations. The SSTm drag sequence is non-monotone and the display grid changed the spacing distribution. No continuum extrapolation of ASTRA is implied. [DPW-IV summary, §V and Table IV](https://ntrs.nasa.gov/api/citations/20100025833/downloads/20100025833.pdf#page=11)

## Tunnel comparison and limitations

NASA identifies the [23 October 2014 revision](https://commonresearchmodel.larc.nasa.gov/home-2/high-speed-crm/experimental-approach/test-conditions/langley-national-transonic-facility/) as superseding earlier Test 197 forces. The original 2010 summary used preliminary numbers in Table II. We reprocessed the same three nominally matched upright sweeps, [92, 97 and 99](https://commonresearchmodel.larc.nasa.gov/experimental-data/ntf-experimental-results/test-197-run-data/), confirmed in the [run log, series 13](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2020/07/T197-Run-Log-final.pdf#page=1). For each sweep, interpolate between adjacent points bracketing CLWALL = 0.500. Use lift squared for CDWALL and lift for CMWALL and AWALL, following [§VI of the workshop summary](https://ntrs.nasa.gov/api/citations/20100025833/downloads/20100025833.pdf#page=8). NASA documents the [corrected fields](https://commonresearchmodel.larc.nasa.gov/experiment-results-search/) and [variable names](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2014/10/NTFT197VarNames.v2.xls).

| Interpolated Test 197 result | Drag, counts | Pitch coefficient | Angle of attack |
|---|---:|---:|---:|
| Mean of three | 268.099 | +0.03994 | 3.0272° |
| Sample standard deviation | 0.941 | 0.00014 | 0.0070° |

Interpolated mean Mach was 0.84968 and Reynolds number 4.995 million. Linear drag interpolation in lift changes the mean by +0.18 count. The repeat spread measures run-to-run variability only. The positive measured pitching moment is intentional. SSTm differs by −0.08140 in moment and −0.739° in incidence.

- NASA's [wall corrections](https://commonresearchmodel.larc.nasa.gov/wall-correction-methods/) address tunnel interference. The blade sting still changes the pressure field near the aft body, wing and horizontal tail. [Support study, §IV](https://ntrs.nasa.gov/api/citations/20120001333/downloads/20120001333.pdf)
- The tunnel wing was manufactured to the nominal loaded shape, then twisted further under load. The revised Test 197 data give a mean wind-on twist change of −1.03° at 91.5% semispan. The model had trips at 10% chord on wing and tail and on the fuselage nose. Its nominal total temperature was 120°F. ASTRA's free-stream temperature input is 310.93 K. These differences prevent a direct free-air comparison. Fixed-incidence support increments cannot simply be added at fixed lift. [NASA support and wing-twist study, pp. 4–10](https://ntrs.nasa.gov/api/citations/20120011933/downloads/20120011933.pdf#page=4)

## Pressure diagnostic

We matched the [Test 197 pressure archives](https://commonresearchmodel.larc.nasa.gov/experiment-results-search/) to the lift brackets by run and point number. At each tap, interpolate pressure coefficient linearly in corrected lift, then average the three sweeps. Use the published pressure coefficients directly. Of 230 locations across nine span stations, 213 remain after excluding five −888 missing readings and 12 leading or trailing endpoints outside the cell-centred comparison. The calculation retains shock-region taps. Each tap receives equal weight.

For each run, slice the grid and surface solution along span at each nominal fraction of the 1156.75 in semispan. Determine the local chord from the extrema of the sliced wing nodes, then interpolate the upper and lower surface values separately in x/c. The SSTm display RMS difference is 0.11056 above the wing and 0.03814 below. The largest absolute discrepancy is 0.496 at 95% semispan and x/c = 0.01 on the upper surface. The RMS of the tapwise repeat standard deviations is 0.00350. This excludes systematic effects from the support, deformation, pressure normalization, tap location and interpolation across moving shocks.

The nine-run results are in [crm_force_deltas.csv](results/crm_force_deltas.csv), [crm_pressure_deltas.csv](results/crm_pressure_deltas.csv) and [crm_ntf_summary.csv](results/crm_ntf_summary.csv). To reproduce from the ASTRA root run `python3 tools/crm_compare.py --out runs/crm-study`. This reads existing surfaces and grids and fetches six checksum-verified NASA files in memory. Add `--forces-only` to use the published run table without the grids and surfaces. No CFD is launched.

### Reproduction details

Use Python 3.9 or later with its standard library. A fresh checkout can regenerate the force comparison directly with `python3 tools/crm_compare.py --forces-only --out runs/crm-force`. The pressure comparison additionally requires the regular stage 4b and three display calculations described in the ASTRA reproduction guide. To keep the larger files elsewhere, pass `--archive PATH` pointing to the directory containing their `grids/` and `runs/` subdirectories. The script checks the archived force coefficients against the public run table.

For offline reuse, save NASA's [run 92](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2014/10/t197R92.csv), [97](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2014/10/t197R97.csv) and [99](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2014/10/t197R99.csv) CSV files. For pressure also save the [92](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2012/11/t197R92p.dat_.zip), [97](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2012/11/t197R97p.dat_.zip) and [99](https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2012/11/t197R99p.dat_.zip) ZIPs. Keep original names and bytes together in one directory and pass `--inputs DIRECTORY`. The script stops if any input digest changes.
