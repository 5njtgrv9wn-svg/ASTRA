# Validation record

## Aircraft at Mach 0.85

The NASA Common Research Model (CRM) is a half-model with a wing, body and zero-incidence horizontal tail. The solver adjusts incidence to hold lift at 0.500 ± 0.001 at a Reynolds number of 5 million based on the reference chord. Lift is therefore a **controlled input** in this study. Drag, pitching moment and the required incidence provide independent comparisons between solutions.

| Mesh | Cells | Lift | Drag | Pitching moment | Incidence |
| --- | ---: | ---: | ---: | ---: | ---: |
| Coarse | 2,462,784 | 0.49986 | 0.03210 | −0.05044 | 2.251° |
| Medium | 3,925,456 | 0.49974 | 0.03026 | −0.04320 | 2.264° |
| Fine | 4,943,448 | 0.49970 | 0.03042 | −0.04484 | 2.276° |
| Display | 14,254,224 | 0.50006 | 0.02864 | −0.04146 | 2.288° |

The table uses SSTm with the transonic stress cap a₁ = 0.355, Roe flux and van Albada limiting. All 12 stage 4b checks passed, including the corresponding series with standard a₁ = 0.31. The large display mesh uses tighter shock spacing and a different tail distribution. Its drag is about 18 counts below the fine-grid result (one count is 0.0001). The refinement sequence is non-monotone. A [separate comparison with DPW-IV and NASA Test 197](crm-study.md) places the SSTm display drag 16.28 counts above the workshop CFD extrapolation and 18.28 counts above the revised wind-tunnel mean. The pressure coefficient RMS difference across 213 common taps is 0.08846. The tunnel support, wing twist and transition trips differ from the free-air calculation. Neither comparison establishes an absolute drag uncertainty.

The [surface pressure integration](surface-loads.md) independently reproduced all 54 pressure drag outputs from nine solutions. Between the fine and display SSTm grids at a₁ = 0.355, pressure drag decreased by 17.98 counts and friction drag increased by 0.15. The fuselage accounts for 9.43 counts of the pressure decrease. The area-weighted 95th percentile of y⁺ was 0.497 on both meshes.

![Mach slices across the wing](results/display_mach.svg)

*Seven cuts through the computed Mach field. Values within 0.06 of Mach 0.85 are transparent. See also the [surface pressure from above](results/display_top.svg).*

### Independent checks of the display run

A clean build regenerated the surface files, grid coordinates and connectivity byte-for-byte on Apple Silicon. All 18 blocks and 60 joins passed the mesh checker, independent Python checker and solver reader. All 363,821 sampled join points matched exactly. The minimum hexahedral volume was positive. Minimum near-wall angle was 20.19° and maximum near-wall growth was 1.195. The checker warned about the first-layer height varying between 1.98 and 6.46 × 10⁻⁶ reference chords against a 5.30 × 10⁻⁶ target. The angle, growth and volume gates are separate checks.

The forces below come from the archived calculations. Their final 1,000 history samples were checked again at release. The pressure/velocity and turbulence residuals all met the four-order criterion for SST. Both SA calculations relied on the single-precision plateau criterion for the turbulence variable (about 2.8 orders).

| Model and limiter | Iterations | Lift | Drag | Incidence | Final 1,000-step drag range |
| --- | ---: | ---: | ---: | ---: | ---: |
| SSTm, van Albada | 2,100 | 0.500061 | 0.028638 | 2.288° | 0.0000190 |
| SA, WENO3 | 3,300 | 0.500110 | 0.028074 | 2.322° | 0.0000408 |
| SA + QCR, WENO3 | 3,950 | 0.499891 | 0.028234 | 2.360° | 0.0000448 |

![Reversed flow near the wing-body junction](results/display_root.svg)

*Near-wall flow reverses at the wing root on the upper trailing-edge side. The red area changes with turbulence closure. The combined reversed area on wing and fuselage was 0.081%, 0.182% and 0.075% of the squared root chord for SST, SA and SA + QCR. Only the two SA runs isolate the QCR change. No measured area was available for comparison.*

## Six more angles on the NACA 0012

![Lift and drag against the tripped Ladson data](results/ladson-polar.svg)

All 18 SSTm runs converged at Mach 0.15 and Reynolds number 6 million. The comparison uses the exact incidences in the [tripped 80-grit measurements](../data/naca0012/forces_ladson_80grit.csv) from the [NASA validation archive](https://tmbwg.github.io/turbmodels/naca0012_val.html). The [separate sweep](results/ladson-polar.csv) uses limits set before the run of 0.055 in absolute lift difference and 15% in relative drag difference. It does not change the original stage 1 scores.

All 18 lift differences were below 0.018. Four drag comparisons missed the limit. At 12.12° the coarse grid exceeded the measured drag by 17.5%, falling to 12.8% on the fine grid. At 14.22° the overpredictions were 26.8%, 22.2% and 20.5% from coarse to fine. The remaining discrepancy at high incidence is much larger than the last grid change. Use caution when predicting drag at those angles. This sweep does not locate stall.

## Validation ladder and exceptions

The [check table](results/checks.csv) includes the original thresholds, all additional comparisons and unfilled visual checks. The [run table](results/runs.csv) contains the reported solver settings and force coefficients, including the follow-up M6 cases. Blank settings were absent from older run metadata. [Reproduction instructions](reproduce.md) explain what can be regenerated.

| Stage | Evidence and limits |
| --- | --- |
| 0 · verification and plate | The release build repeated all 92 judged manufactured-solution orders, minimum 1.82 against 1.8. Incompressible pressure is compared about its mean when the gauge is free. The three planned plate grids met the friction criterion. An extra 816-cell grid missed by 2.22% against 2%. |
| 1 · NACA 0012 | All 12 checks passed at Mach 0.15. See the [NASA Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/naca0012_val.html) for the geometry and experimental conditions. |
| 2a · RAE 2822 | At a₁ = 0.355 the fine-grid lift and shock location passed. Pressure RMS away from the shock was 0.0986 against 0.08. A suspect leading-edge measurement remains in the primary result. Standard a₁ also missed lift. The alternative stress cap was chosen after the initial lift comparison. |
| 2b · block joins | Splitting the fine mesh into eight blocks changed lift by 1.4 × 10⁻⁶ and drag by 1.9 × 10⁻⁷. The three-block layout changed lift by 0.04% and drag by 0.32%. No step was seen during visual review. The automated table leaves that manual item unscored. |
| 3 · ONERA M6 | Lift and drag passed. On the original grid the largest shock offset was 0.096 chord. Refinement reduced the 80% span error to 0.014, but at 20% span the refined SA and SST results remained 0.051 and 0.055 chord aft against a 0.04 limit. Shock merging remains a visual check. AUSM+-up with WENO3 stalled in one medium-grid trial. |
| 4a · CRM wing-body | Shortening the nose and tail cells reduced fine-grid drag from 0.02878 to 0.02704 at a₁ = 0.355, just above the 0.0270 limit. Standard a₁ yielded 0.02697. The comparison uses [workshop CFD statistics](https://ntrs.nasa.gov/citations/20130003238). |
| 4b · CRM with tail | All planned numerical and reporting checks passed. See the resolution sensitivity above. |

The code checks unrestricted reconstruction in a shock tube for information only. The 12 limited combinations of Roe, HLLC and AUSM+-up with van Albada, minmod, Koren and WENO3 passed. Unrestricted reconstruction showed about 16–17% density overshoot. See [the verification source](../solver/verify/test_shock.cpp) for the exact Riemann problem and error measures.
