# P3-ID targeted review: interpolation and signed distance error

Date: 19 December 2026. Scope: postprocess existing records and stored spectra only. The original experiments, manuscript, Stage E and SAR are unchanged. No new wave propagation, source generation, inversion experiments or statistical resampling.

## 1. Matched comparison and verification

We compare A (native density peak, OLS time on frequency) with C (WW3 FP0-style interpolated peak, same regression orientation). For the wave-model-based experiment, match by case and start hour and require the saved pass-proxy flag under all four configurations. For the controlled experiment, use end-to-end records, match source ID, arm and receiver, and require saved occupancy acceptance under all four configurations. The 105 controlled A/C windows have exactly equal start and stop times and the same reference distance; the wave-model matched A/C records also share their reference distance. Each window spans 18 hours with 19 hourly samples. The reference is the contribution-weighted distance of the native peak observations, not a unique source point.

The four existing input hashes agree with the archive checkpoint inventory. Recomputing peaks and regression summaries from the archived wave-model buoy spectra (not rerunning the forward model) reproduced the matched A and C distances within 2.28e-12 km and R² within 5.56e-16. The controlled comparison uses archived factorial summaries; its raw propagation spectra are not in the recovered collection.

## 2. Results

All 264 matched cases have higher R² and a higher estimated distance under C than A. Absolute error changes differ.

| Group | N | Worsened | Median signed A (%) | Median signed C (%) | Median absolute A (%) | Median absolute C (%) | Median paired absolute error change (pp) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wave-model all | 159 | 0 | -58.91 | -31.30 | 58.91 | 31.59 | -22.66 |
| Wave-model control | 73 | 0 | -52.41 | -26.07 | 52.41 | 26.07 | -31.32 |
| Wave-model joint | 86 | 0 | -65.36 | -38.12 | 65.36 | 38.12 | -21.60 |
| Controlled all | 105 | 87 | +5.29 | +48.87 | 13.36 | 48.87 | +33.25 |
| Controlled control | 53 | 42 | +4.00 | +45.80 | 14.22 | 45.80 | +31.59 |
| Controlled joint | 52 | 45 | +5.65 | +49.43 | 10.67 | 49.43 | +36.59 |

Paired medians are computed per-record and need not equal differences of group medians.

Wave-model: all 159 native estimates are underestimates; after interpolation 147 remain underestimates and 12 become overestimates. All 159 improve, including the 12 crossings. Controlled: 64 native overestimates all worsen. Of 41 native underestimates, 5 remain underestimates and improve, 13 cross the reference but improve, and 23 cross sufficiently far to worsen. Thus 87 = 64 + 23. All 18 remaining records improve; there are no ties.

The accounting follows the exact inequality: for d_C > d_A and the common positive reference d_ref, absolute error worsens if and only if (d_A + d_C)/2 > d_ref. This separates the distance-increasing effect from its dependence on baseline bias. It is not a physical causal explanation for the initial bias or for the interpolation response.

## 3. R² and regression slope

For positive OLS time-on-frequency slope beta, the inferred distance is K beta, with K = 9.81*3600/(4*pi*1000). On the same observation times beta = r*s_t/s_f, where r is positive correlation, s_t is temporal standard deviation and s_f is peak-frequency standard deviation. Thus beta_C/beta_A = sqrt(R²_C/R²_A) * s_f,A/s_f,C. The ratios of frequency standard deviations can be obtained exactly from the saved slopes and R² without raw peak series; their values were cross-checked directly against the wave-model spectra.

| Experiment | Median R² A | Median R² C | Median paired change in R² | Median slope ratio C/A | Median frequency SD ratio C/A | Frequency SD reduced |
|---|---:|---:|---:|---:|---:|---:|
| Wave-model | 0.7000 | 0.8892 | +0.1853 | 1.7152 | 0.6761 | 158/159 |
| Controlled | 0.7333 | 0.9680 | +0.2282 | 1.4113 | 0.8218 | 102/105 |

A larger correlation and generally narrower temporal frequency spread both contribute algebraically to the steeper time-on-frequency regression. The ratios are of standard deviations, not min–max spans. The observed median ratios must not be multiplied as if they represented a paired individual.

## 4. Lowest-frequency evidence

Distinguish the absolute lowest available spectral bin (0.042 Hz) from the lowest occupied native bin within each selected 19-sample window.

- Wave-model: directly extracting native peaks from preserved hourly spectra shows zero occurrences of the absolute lowest bin in all 159 windows. Every window's samples at its lowest occupied native bin have a positive mean interpolation shift; the median of the 159 window-level mean shifts is +0.004322 Hz. The mean shift of the other samples is negative in 121 windows (median -0.001646 Hz).
- Wave-model: the lowest occupied bin group's additive contribution to the change in the centered time–frequency cross-product, sum((t - mean(t)) * (f_C - f_A)), is negative in all 159 windows. Total cross-product falls in 139 windows. This is a descriptive decomposition of the observed peak adjustments, not an intervention or a physical causal estimate.
- Controlled: the six distinct saved native frequency spans each uniquely identify a pair of minimum/maximum bins on the inherited float32 source grid (matched with relative tolerance 1e-7, absolute 1e-9 Hz). The minimum occupied native frequency ranges from approximately 0.05590 to 0.06764 Hz across the 105 records, well above the global 0.042 Hz bin. The boundary-bin hypothesis therefore cannot explain the 87 worsened records. Two windows have nonzero saved FP0 zero-neighbour counts (6 and 8 samples); both improve, and neither uses the global lowest bin. No denominator safeguards were used in the matched controlled windows.
- Controlled: 76 records contain two distinct native frequencies (65 worsen), 27 contain three (20 worsen), and 2 contain four (both worsen). The summaries do not determine the hourly interpolation shifts by occupied bin, so the wave-model within-window result cannot be asserted for the controlled population. The raw controlled received spectra or hourly paired peak sequences would be needed to test that particular mechanism. No simulation is needed to communicate the supported finding.

## 5. Decision and restrictions

The apparent contradiction is resolved at the level of signed-distance bias and the shared direction of the fitted-slope shift. The physical origin of the baseline bias and the detailed source of FP0 peak shifts in the controlled population remain unresolved. The experiments differ in input source construction, propagation assumptions and observation-window selection (overlapping wave-model windows versus an earliest eligible window per source–receiver record in the controlled population); their contrast is not a single-factor controlled comparison. Records and especially overlapping windows are correlated, so the counts and medians are descriptive, with no inferential p-values or confidence intervals.

**Close this bounded diagnostic with the remaining spectral mechanism explicitly qualified.** No new simulations, no manuscript revision and no public repository release. The prior archive limitations, bootstrap calibration qualification and Stage E checksum discrepancy remain open independently.
