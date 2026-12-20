# P3-ID — Continuous geographical displacement diagnostic
19 December 2026 | Existing records only | Recommendation: FREEZE after independent review

## Definition and verification

The continuous displacement requested by the reviewer is the great-circle distance between each reconstructed source location and its corresponding contribution-weighted reference centroid. It measures point reconstruction discrepancy without assigning either point to a geographical grid. It is NOT the radial distance error, and the reference centroid is not a unique true storm location.

Using the spherical Earth radius of 6371 km specified by the frozen experiment, we compute the central angle using atan2(norm(cross(u,v)), dot(u,v)), where u and v are the unit Cartesian vectors of the two archived positions. The resulting distances are in km. Signed release-time error is reconstructed minus reference release hour; negative indicates earlier inferred generation.

The input factorial_records.csv SHA-256 matches the archive checkpoint inventory. We checked 573 accepted configuration-record rows in the end-to-end mode: maximum difference from archived geographic_error_km is 6.37e-12 km; maximum signed time discrepancy is 9.10e-13 h. The archived absolute time errors also agree. No spectrum generation, propagation, inversion or resampling was performed.

The all-four common population contains 105 source–receiver–arm keys (53 control, 52 joint), identical to the A/D common population used in the geographical diagnostic. For every key, reference centroid, reference release time, start/stop time and bearing are identical under A,B,C,D. Configuration A = native peak/time-on-frequency; B = native peak/frequency-on-time; C = interpolated peak/time-on-frequency; D = interpolated peak/frequency-on-time.

## 1. Continuous displacement in the common population

| Arm | Configuration | N | Median (km) | IQR (km) | 90th percentile (km) |
|---|---|---:|---:|---:|---:|
| Control | A | 53 | 546.06 | 319.41–1282.80 | 1932.48 |
| Control | B | 53 | 1476.63 | 921.75–2018.47 | 2621.03 |
| Control | C | 53 | 1710.85 | 1186.69–2416.14 | 3412.28 |
| Control | D | 53 | 1935.37 | 1594.33–2577.62 | 3534.43 |
| Joint | A | 52 | 405.15 | 254.03–880.70 | 1925.43 |
| Joint | B | 52 | 1544.55 | 1046.12–2139.65 | 2652.93 |
| Joint | C | 52 | 1765.19 | 1368.76–2832.18 | 4032.13 |
| Joint | D | 52 | 1983.97 | 1649.13–2882.15 | 4134.77 |

Primary matched A/D contrast: 46/53 control and 47/52 joint records have greater geographical error under D than A (93/105 overall; 12 reduce; zero unchanged). The median paired change D−A is +1460.21 km overall (+1460.21 km control; +1463.10 km joint). Group medians are not paired differences. All-four summaries are descriptive; A/D change does not isolate peak extraction from regression orientation. Records share sources and receivers; no inference treating the 105 as independent draws is performed.

For each configuration's own accepted population: control A median 546.06 km (n=53), D 2720.04 km (n=90); joint A 405.15 km (n=52), D 3174.51 km (n=90). The primary common-record result is not confounded by unequal acceptance counts. All four configurations' own and common-population summaries are supplied in the CSV.

## 2. Complementary time displacement

| Arm | Configuration | Median absolute time error (h) | Median signed time error (h) |
|---|---|---:|---:|
| Control | A | 14.25 | −4.07 |
| Control | D | 46.49 | −46.49 |
| Joint | A | 10.29 | −6.16 |
| Joint | D | 47.28 | −47.28 |

On the 105 common records D increases absolute time error in 93 and decreases it in 12 (median paired increase +35.03 h). Every D release estimate is earlier than its reference on this sample. These time and location trends arise from the same fitted reconstruction and are not independent validation evidence.

## 3. Disposition

The continuous result corroborates the frozen grid-based diagnostic without relying on the placement of grid boundaries. It does not establish error magnitudes for actual observed swell, prove that a particular configuration is universally preferable, or isolate the physical mechanism of FP0 interpolation. The centroid-based error is conditional on the prescribed distributed source and contribution-weighted native peak reference definition. We have not generated new grid scales, reweighted sources, or resampled records.

**Recommend freezing this separate bounded reviewer diagnostic.** No original file changes, new simulations, manuscript revisions or public release. Prior bootstrap calibration and Stage E checksum qualifications remain.
