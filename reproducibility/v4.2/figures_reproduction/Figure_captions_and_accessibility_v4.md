# P3-ID — Captions and accessibility descriptions (v4.0 figure package)

The names and numbering follow v3.3: Figures 1–3 are rebuilt from independently verified diagnostic CSVs, not recovered original plotting scripts. Figure 4 is the unchanged PDF/SVG/PNG from the frozen Stage E figure bundle; its script, source data and original accessibility description are included in source/P3-ID_StageE_Figure_v01.zip. No new simulation, regression or resampling was run in this figure rebuild.

## Figure 1 — Improved statistical fit versus physical accuracy

**Caption.** Changes in the coefficient of determination (horizontal axis) and absolute relative source-distance error (vertical axis, percentage points) when native peak frequencies are replaced by interpolated peak frequencies while retaining time-on-frequency OLS (A to C). (a) 159 common accepted, overlapping windows from the wave-model-based synthetic experiment. (b) 105 records accepted by all four configurations in the controlled synthetic population. Both panels use identical axes. Circles denote control and squares joint. Dashed lines denote zero change; positive vertical values indicate increased physical distance error. All plotted records improve statistical fit, but none of the wave-model-based windows and 87 of the controlled-population records increase distance error. The wave-model windows overlap and are not independent; the controlled records are not independent storms either.

**Alt text.** Two scatterplots share the same axes. All points have positive R-squared change. All 159 wave-model-based windows lie below zero error change, whereas 87 of 105 controlled synthetic records lie above zero. Blue circles mark control records and orange squares joint records.

**Extended description.** The horizontal range covers a change in R-squared of approximately 0 to 0.35. The common vertical scale spans −80 to 260 percentage points. Improvement in the wave-model experiment ranges approximately from −65.2 to −1.83 percentage points. Controlled comparisons range from −31.9 to +239.6 percentage points; the fraction with worsening error is 82.9%. The source CSV supplies each plotted regression and error difference, including the population label.

## Figure 2 — Geographical aggregation and occurrence

**Caption.** Dependence of reconstructed source-occurrence agreement on geographical grid size for A (native peak frequencies, time-on-frequency regression) and D (interpolated peak frequencies, frequency-on-time regression), separately in control and joint populations. (a) Ratio of reconstructed to reference occupied cell-day counts; the dotted line denotes equal counts. (b) Spatial Jaccard overlap without the day index. (c) Cell-day Jaccard overlap including the day index. The five tested grid sizes are displayed as discrete, equally spaced categories. Each configuration is evaluated against the reference for its own accepted population; the shared-record comparison is reported separately. At 0.25° the counts are equal but cell-day overlap is zero. Even at 10°, cell-day agreement remains limited, particularly for D.

**Alt text.** Three charts distinguish counts, spatial overlap and cell-day overlap at five grid sizes. A is solid blue, D dashed orange; control is a filled circle and joint an open square. Fine-grid counts coincide even though cell-day overlap is zero. At 10°, cell-day overlap is about 0.26–0.27 for A and 0.01–0.04 for D.

**Extended description.** At 10°, the accepted-population cell-day Jaccard values are A control 20/77 = 0.260, A joint 20/74 = 0.270, D control 2/157 = 0.013 and D joint 6/151 = 0.040. A and D do not necessarily accept the same records; the diagnostic source tables include separate common-record comparisons. The count ratios rise above one at coarser grid sizes. The accessible CSV includes the numerator and denominator counts for each overlap metric. Jaccard similarity is not the fraction of correctly located storms.

## Figure 3 — Pacific atmospheric interpretation sensitivity

**Caption.** Sensitivity of the difference in receiver-directed along-path wind component (D minus A) to temporal resampling of 2015 Pacific swell observations. (a) Median differences and central 95% resampling ranges for instantaneous wind and wind averaged over the preceding 6, 12 and 24 hours. Groups of markers are horizontally offset for readability. (b) Percentage of retained common-domain paired resamples with larger wind component for D. (c) Retained paired resample percentage and count out of 10,000 initial pairs per block length. Block lengths of 3, 6, 12 and 24 hours are displayed as discrete categories. The retained subsets differ; every range in (a) includes negative values. These ranges are descriptive, not calibrated confidence intervals; the comparison does not establish physical correctness of either reconstructed source.

**Alt text.** Three panels show wind differences, percentages with D greater than A, and retained sample counts. All median differences are positive, but all displayed central 95% ranges include negative values. The positive-difference fractions and common-domain coverage fall as block length increases. Distinct colours, markers and line styles identify wind averages.

**Extended description.** Retained counts for 3, 6, 12 and 24 h are 9,716, 9,054, 7,390 and 5,809. For instantaneous winds, D exceeds A in 91.06%, 88.15%, 79.00% and 71.70% of retained pairs, respectively. For preceding 24-h average winds these fractions are 97.24%, 95.82%, 91.20% and 85.51%. Median instantaneous differences are 11.83, 11.43, 10.83 and 10.22 m/s; central range lower endpoints are all negative. The underlying numerical table includes all plotted averages and endpoints. The declining percentages cannot be attributed to block length alone because the common-domain samples also change.

## Figure 4 — Conditional Stage E recovery

Unchanged original frozen figure bundle (see source/StageE_caption_and_accessibility.md for the full caption, alt text, extended description and accessible numerical table). It shows the model-matched three-receiver experiment, and does not establish real-ocean source recovery or robustness to source-model inadequacy. Do not substitute newer runs.

## Accessibility verification and limitations

Figures 1–3: English axis/legend labels, colour-blind-friendly palette, shape and line-style redundancy, explicit zero/reference lines, accessible numerical CSVs and text descriptions. SVG roots have title and description metadata, with text preserved as text. All PDF figures are vector, one page each, with embedded TrueType fonts and selectable text; no fully tagged PDF is claimed. PNG versions are 320 dpi for Figures 1–3; Figure 4 uses the original frozen PNG. The rendered Figures 1–3 were visually inspected for overlap/clipping. Final assembled manuscript size and reading order must be checked after layout.
