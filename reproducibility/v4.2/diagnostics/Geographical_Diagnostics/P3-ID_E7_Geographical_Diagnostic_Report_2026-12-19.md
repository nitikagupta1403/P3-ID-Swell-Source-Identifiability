# P3-ID — geographical occurrence diagnostic and audit
19 December 2026 | Bounded existing-record analysis | No simulations or additional resampling

## Scope and verification

Using the 384 end-to-end A/D rows of the frozen factorial catalogue (32 sources, two populations, three receivers, two configurations), we independently re-created occupancy sets at the five already frozen grid scales (0.25°, 1°, 2.5°, 5°, 10°). Latitude bins are anchored at −90°, longitude at −180° with wraparound, and release-day index is floor(release hour / 24), including negative values. Occupancy is binary: a source-receiver observation adds one cell-day to the set, and a duplicate does not add another occurrence. Spatial overlap removes the day index. This is not a storm census or a calibrated real-world estimate of occurrence.

All six input SHA-256 values match the archive inventory. The independent deterministic code reproduced all 80 occupancy metric rows, 6,556 source membership rows, 6,504 regional difference rows, 40 change metric rows, 80 thinning metric rows and 6,768 thinning map rows against their frozen files (numeric tolerance 1e-12; integer counts exact). No new draws were generated for the resampling results. The 10 saved resampling rows are present; disjoint reference/reconstructed sets imply all subsets have zero overlap, so the zero-width ranges at 0.25° are structural rather than calibrated uncertainty intervals.

## 1. Native A and interpolated/reverse D on their own accepted records

A uses native peak frequencies and time-on-frequency regression; D uses interpolated peak frequencies and frequency-on-time regression. A accepted 53 control and 52 joint records; D accepted 90 of each. A/D differ in two methodological factors. The comparisons here are conditional on these frozen settings and populations.

| Resolution | A control | A joint | D control | D joint |
|---|---:|---:|---:|---:|
| 0.25° | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1° | 0.0095 | 0.0196 | 0.0000 | 0.0000 |
| 2.5° | 0.0505 | 0.0510 | 0.0057 | 0.0000 |
| 5° | 0.1222 | 0.1647 | 0.0060 | 0.0118 |
| 10° | 0.2597 | 0.2703 | 0.0127 | 0.0397 |

Table: Cell-day Jaccard = size of intersection / size of union. Larger is closer agreement.

At 0.25° the accepted reference and reconstructed sets in each group have cardinality equal to the number of accepted records. No two accepted records in either corresponding set collide at this resolution. Thus a ratio of one arises mechanically from assigning one unique cell-day per accepted record; it is not evidence of geographical skill. All four sets have zero cell-day overlap, but joint A does have nonzero purely spatial overlap (0.0101). State zero **cell-day** overlap, not zero spatial overlap in all groups.

At 10°:

| Population/config | Ref cell-days | Rec cell-days | Count ratio | Shared cell-days / union | Cell-day Jaccard | Spatial Jaccard | Ref spatial cells | Rec spatial cells |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Control A | 46 | 51 | 1.109 | 20/77 | 0.2597 | 0.4667 | 10 | 12 |
| Joint A | 43 | 51 | 1.186 | 20/74 | 0.2703 | 0.5333 | 9 | 14 |
| Control D | 69 | 90 | 1.304 | 2/157 | 0.0127 | 0.1379 | 12 | 54 |
| Joint D | 68 | 89 | 1.309 | 6/151 | 0.0397 | 0.1186 | 11 | 55 |

The reconstructed count exceeds the accepted-reference count at coarser resolution because reference records merge into shared cell-days more often than their reconstructed counterparts. Larger counts do not imply additional generation events. The spatial-only overlap is higher than cell-day agreement, but this comparison is not a separate controlled decomposition of time error because the two Jaccard denominators differ. D produces far more occupied spatial cells than the accepted reference.

## 2. Record selection does not account for all discrepancies

On the A/D common accepted records within each arm (53 control and 52 joint), reference cell-day sets agree exactly across configurations. At 10°:

| Comparison | Ref cell-days | Rec cell-days | Shared/union | Cell-day Jaccard | Spatial Jaccard | Ref spatial cells | Rec spatial cells |
|---|---:|---:|---:|---:|---:|---:|---:|
| Control A | 46 | 51 | 20/77 | 0.2597 | 0.4667 | 10 | 12 |
| Control D | 46 | 53 | 2/97 | 0.0206 | 0.1714 | 10 | 31 |
| Joint A | 43 | 51 | 20/74 | 0.2703 | 0.5333 | 9 | 14 |
| Joint D | 43 | 52 | 1/94 | 0.0106 | 0.1389 | 9 | 32 |

The worse D overlap remains on equal accepted populations with identical reference sets, so the difference cannot be explained solely by sample acceptance. This does not isolate interpolation from regression orientation or establish A as universally preferable. Selection itself also matters: of the 96 eligible records per arm, A accepts 53/52; D accepts 90/90. Report the eligible and accepted-reference comparisons distinctly.

## 3. Joint-minus-control maps

Let n(i,j) be number of occupied cell-days at spatial cell (i,j), and Delta = n_joint − n_control. The normalized change error is sum over spatial cells of abs(Delta_reconstructed − Delta_reference) divided by the total reference cell-days across both populations. It is dimensionless, can exceed one, and is not a misclassification percentage.

| Configuration | Accepted-reference error at 0.25° | Error at 10° | Matched across arms error at 10° |
|---|---:|---:|---:|
| A | 1.8286 | 0.2584 | 0.1233 |
| D | 1.9667 | 0.6861 | 0.6815 |

Arm-matched comparisons use 42 A and 89 D source–receiver pairs accepted in both populations; these are distinct from the A/D common-record comparison above. At 10° the accepted-reference A net difference of −3 cell-days becomes 0, whereas D retains the net −1 despite substantial geographical change-map discrepancy. For matched D the net −1 likewise persists despite error 0.6815. A net count change alone is insufficient evidence of geographically faithful change.

## 4. Prescribed removal of eight southern sources

The source thinning removes alternating IDs from the 16 sources with center latitude below −50° (eight removed, same matched control IDs). This fixed construction tests a known synthetic reduction, not a new simulation. Comparing eligible references to each operational reconstruction:

| Scale | Arm/config | Ref lost cell-days | Rec lost cell-days | Shared loss counts in spatial cells | Exactly shared lost cell-days |
|---|---|---:|---:|---:|---:|
| 0.25° | Control A | 24 | 17 | 0 | 0 |
| 0.25° | Joint A | 24 | 13 | 0 | 0 |
| 0.25° | Control D | 24 | 24 | 0 | 0 |
| 0.25° | Joint D | 24 | 24 | 0 | 0 |
| 10° | Control A | 21 | 17 | 12 | 8 |
| 10° | Joint A | 20 | 13 | 12 | 7 |
| 10° | Control D | 21 | 24 | 5 | 1 |
| 10° | Joint D | 20 | 23 | 5 | 3 |

Important terminology: archived overlap_loss is the sum across spatial cells of the minimum of the lost cell-day counts (days collapsed), not intersection of the lost cell-day sets. We verified the archived value and additionally computed exact lost-cell-day intersection directly from the stored catalogue. These are not interchangeable. At 0.25°, D matches eligible-reference total loss (24) in both populations yet no lost cell-days coincide. At 10°, D overlaps exactly in only 1 (control) and 3 (joint) lost cell-days; spatially aggregated loss overlap is 5 in each. The additional exact intersections are deterministic postprocessing from existing records, not simulation or resampling.

## 5. Interpretation and disposition

Prioritize persistent coarse-scale disagreement and the common-record control in v4.0, with fine-grid count equality as an illustration—not the primary evidence. Preserve the distinction between unique cell-days, individual source-receiver records, actual storms, and purely spatial cells. The grids are fixed longitude-latitude bins with fixed origins; we make no assertion about all grids, day boundaries, basins or operational climatologies. No new grid shifts, resampling or sensitivities were authorized. Coarse resolution generally improves overlap in these archived comparisons but does not eliminate the discrepancies. No calibrated statistical inference is claimed.

**Recommendation: FREEZE the bounded geographical diagnostic.** Existing interpolation and bootstrap qualifications remain. Stage E checksum and executable/data provenance remain outstanding. No original files changed; no manuscript edit, new simulations, or public release performed.
