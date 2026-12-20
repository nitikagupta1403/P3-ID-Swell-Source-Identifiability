# Conditional source-location recovery using spectral time series

## Manuscript caption (figure number to be assigned)

Conditional comparison of spectral time-series inversion (M2) and screened timing-only inversion with known source envelope (M1-A) in a model-matched, three-receiver synthetic experiment. (a) Fraction of 20 realisations per bearing spread accepted and recovered within 250 km of the prescribed source under full (extended) coverage and empirical record placement. Rejected fits count as failures; counts are given beside each bar. (b) Median paired reduction in great-circle location error (M1-A minus M2) among realisations accepted by both methods, with indicative 95% percentile bootstrap intervals and the number of jointly accepted pairs. Positive reductions favour M2. The same realisations are reused across coverage scenarios. All realisations share one prescribed source configuration and a source-informed spatial prior; these results demonstrate conditional recovery in the tested configuration, not realistic ocean-source recovery or robustness to source-model misspecification.

## Alt text

Two aligned panels compare screened peak-timing inversion M1-A with spectral time-series inversion M2 for three receivers in a model-matched synthetic experiment. At 90 degrees, full coverage gives 6 versus 20 recoveries out of 20 and empirical placement gives 5 versus 20. At 180 degrees, the counts are 20 versus 20 and 13 versus 20. All four paired location-error reductions favour M2; medians are 349, 336, 128 and 145 km respectively. Rejected fits count as recovery failures; paired errors use jointly accepted fits only.

## Extended accessible description

The left panel contains horizontal paired bars with a blue hatched bar for M1-A and a solid orange bar for M2. The right panel displays median paired error reductions as diamonds with horizontal bootstrap intervals, numerical endpoints, and the count of jointly accepted realisations. Two rows per bearing spread represent full extended coverage and empirical placement. The recovery criterion combines fit acceptance and location error within 250 km; it is not simply the acceptance rate.

| Bearing spread | Scenario | M1-A recovery | M2 recovery | Gain (percentage points) | Paired reduction (km), 95% interval | Jointly accepted pairs |
|---|---|---:|---:|---:|---|---:|
| 90° | Full coverage (extended) | 6/20 | 20/20 | 70 | 349 [196, 545] | 20 |
| 90° | Empirical placement | 5/20 | 20/20 | 75 | 336 [196, 733] | 19 |
| 180° | Full coverage (extended) | 20/20 | 20/20 | 0 | 128 [77, 158] | 20 |
| 180° | Empirical placement | 13/20 | 20/20 | 35 | 145 [87, 235] | 20 |

At 180° with full coverage, the 250 km threshold does not distinguish the two methods, but the paired continuous errors do. These sample-specific bootstrap intervals do not establish accuracy in the real ocean or equivalence between methods when recovery counts tie.

## Provenance and reproduction

The figure reproduces the four rows of main-text Table 9 in manuscript assembled v2. Source file codes: E0-extended (full coverage), E2r (empirical placement), M1-A-screened, M2. The frozen summary and paired CSVs are distributed unchanged with the original checksum manifest. The plotting script validates both SHA-256 checksums before rendering, checks recovery counts and paired gains, and reverses the sign and interval endpoints of the archived M2-minus-M1 error differences to show reductions. No inversion or bootstrap was re-run. Display values are rounded to the nearest kilometre; unrounded data remain in the source tables.

Run from the unpacked directory: python plot_stageE_recovery.py --source-dir . --output-dir .

Dependencies: Python 3, NumPy, Matplotlib. SVG includes title, description and role metadata; PNG includes descriptive metadata. PDF uses embedded TrueType fonts and selectable text; a fully tagged PDF is not claimed. Supply the alt text in the final journal submission interface or manuscript format.
