# P3-ID — Pacific atmospheric interpretation
19 December 2026 | Bounded existing-data diagnostic | No new storm tracking, simulations, resampling or manuscript edits

## 1. Verification and scope

The original six inputs match the archive inventory SHA-256 values. The 109-hour selected ridge, archived point and paired atmospheric samples, preceding-wind summaries, spatial–temporal decomposition and recovered merged ERA5 NetCDF were used as existing evidence. No new event selection, storm tracking, bootstrap draw, or external atmospheric download was performed. The ERA5 file was read via the system NetCDF C library; the diagnostics are reproducible without h5py.

Recalculated full-window distance, bearing, coordinates and release time agree with all four archived point reconstructions to numerical precision (maximum distance difference 6.37e-12 km and release-time difference 2e-9 seconds). Using the archived nearest-grid/time rule on the 0.25°/3-hour ERA5 fields, we verified the coverage status of 160,004 archived matched-record rows (160,000 resampled configuration-records and four point estimates), with 144,670 within domain. Raw wind components, ice and receiver-directed projection agreed; maximum raw projected-wind discrepancy 7.11e-15 m/s. All 144,666 covered resampled configuration-records have archived 6, 12 and 24-hour preceding wind means, which agree with direct piecewise-linear integration to numerical precision (largest discrepancy 7.82e-14 m/s). All 40 paired-summary rows and all 31,969 archived spatial–temporal decomposition rows were verified. These checks verify deterministic postprocessing, not physical accuracy of a source location or statistical calibration. Original ridge selection from the complete buoy spectrum and original acquisition timestamps are not independently certified by this task.

## 2. Same observations, different effective origins and wind context

The common 109 observations cover 30 April 2015 11 UTC to 4 May 23 UTC, at buoy 32012 (19.4°S, 85.1°W). Bearing = 205.33755° (spectral-density and first directional-resultant weighted). Observed-swell interpolation here is the equally spaced three-point quadratic calculation, not synthetic FP0.

| Config | R² | Distance km | Latitude | Longitude E | Estimated release UTC (25 Apr 2015) | Along-path wind m/s |
|---|---:|---:|---:|---:|---|---:|
| A | 0.937579 | 8126.196 | −65.81879 | 183.12168 | 13:02:04 | −9.27498 |
| B | 0.937579 | 8667.211 | −64.56280 | 171.90099 | 01:35:08 | +4.79912 |
| C | 0.955388 | 8292.344 | −65.52293 | 179.56604 | 08:33:27 | −3.35602 |
| D | 0.955388 | 8679.555 | −64.52465 | 171.65845 | 00:19:07 | +8.69764 |

A and D differ by 553.36 km of inferred distance (same bearing) and 12 h 43 min of release time. The receiver-directed wind differs by +17.97262 m/s (D minus A). Wind was sampled at nearest ERA5 grid point and nearest 3-hour time (A 25 Apr 12 UTC; D 25 Apr 00 UTC), not at the exact inferred coordinate/time. At all four point grid cells, archived ice concentration is zero on the release UTC day; this is not a claim of ice-free propagation over all paths or complete fetch history.

Dropping the first ten lower-energy/secondary-peak observations from the already selected ridge preserves the distance ordering A < C < B < D. Distances increase by 305.13–554.86 km, and releases shift earlier by approximately 7.1–13.1 hours (more precise than the prior manuscript's broad 5–13 h statement). This is sensitivity to the selected observation interval rather than validation of a better choice. The preceding wind analyses concern the original 109-hour ridge and its stored resamples; no new ERA5 matching for the trimmed fit is reported.

## 3. Stored paired resampling evidence

| Block h | Common retained pairs | D>A instantaneous (%) | Median D−A instantaneous (m/s) | Central 95% range (m/s) | D>A preceding 24 h (%) | Central 95% preceding 24 h range (m/s) |
|---|---:|---:|---:|---|---:|---|
| 3 | 9716 | 91.06 | 11.83 | −12.03 to 21.83 | 97.24 | −0.24 to 14.19 |
| 6 | 9054 | 88.15 | 11.43 | −13.06 to 23.17 | 95.82 | −1.49 to 15.28 |
| 12 | 7390 | 79.00 | 10.83 | −15.59 to 24.19 | 91.20 | −3.10 to 17.64 |
| 24 | 5809 | 71.70 | 10.22 | −15.83 to 26.76 | 85.51 | −6.71 to 19.96 |

For instantaneous wind, the stricter point-estimate sign pattern (A negative and D positive) appears in 65.44%, 60.59%, 55.47%, and 51.83% of retained pairs in order of increasing block length. D>A is not equivalent to a sign reversal. The positive median difference is robust as a descriptive feature of the retained sets; the exact point-estimate sign contrast is not universal. Every central 95% paired difference range includes negative values for all four wind-averaging windows at all block lengths. The retained sets are progressively smaller and different, not random missingness or independent observations. The preceding wind averages are at fixed inferred grid cells, not on evolving storm trajectories. They use a piecewise-linear representation of the archived discrete wind times integrated only to the inferred release time. No calibrated confidence interval, causal inference, or probability of source correctness is established.

The symmetric two-order spatial–temporal decomposition closes algebraically (maximum residual 7.11e-15 m/s):

| Block h | Mean spatial contribution (m/s) | Mean temporal contribution (m/s) | Mean total difference (m/s) |
|---|---:|---:|---:|
| 3 | 4.492 | 6.164 | 10.656 |
| 6 | 4.913 | 5.168 | 10.081 |
| 12 | 5.488 | 3.203 | 8.691 |
| 24 | 6.504 | 1.661 | 8.165 |

These are descriptive allocations of a wind-field sampling difference, not isolated causal effects. The relative contributions vary with block length and retained subset.

## 4. Published historical context — Cavaleri et al. (2022)

Source inspected: Cavaleri, L., Benetazzo, A., Bertotti, L., Bidlot, J.-R., Pomaro, A. and Portilla-Yandun, J. (2022), The 2015 exceptional swell in the Southern Pacific: Generation, advection, forecast and implied extremes. Progress in Oceanography 206, 102840. DOI: 10.1016/j.pocean.2022.102840. Archived Library PDF: Cavaleri_The-2015_2022.pdf; Section 3, p. 2, discussion of Figs. 2 and 3.

The published study used wind/wave modeling and satellite comparison. It describes storm evidence from 25 April, a developed storm on 26 April, and peak conditions at approximately 27 April 00 UTC. It associates a northeastward swell component (including waves reaching Galápagos) with the storm's northwest sector around its Fig. 3 point B (52°S, 144°W). This is a representative modeled sector in an evolving storm, NOT a known ground-truth point or release time for the exact 109-hour buoy ridge analyzed here.

For explicit context only, using the existing reconstructed coordinates and reference sector from the publication (no storm association performed):

| Config | Great-circle separation from published point B (km) | Estimated release before 27 Apr 00 UTC (h) |
|---|---:|---:|
| A | 2386 | 35.0 |
| B | 2851 | 46.4 |
| C | 2526 | 39.4 |
| D | 2862 | 47.7 |

The four effective origins are substantially south/west of this later published sector, and the inferred release times are earlier. These are contextual distances and time offsets, not physical reconstruction errors. The published storm is spatially distributed, evolves in time and can generate wave energy along its evolution; the sector relates specifically to the modeled northeastward swell, not a single known point release of our ridge. Thus the broad event identification is supported, but this comparison neither independently validates A/D nor establishes which point is physically closer to the true origin. In particular, the following interpretations are NOT supported: D is physically correct because local winds align; A is wrong because its sampled instantaneous winds oppose propagation; the pressure-minimum track fixes the true swell source; the published point B is a target for tuning the inversion.

## 5. Decision

Freeze the atmospheric interpretation as a **demonstration of sensitivity of inferred atmospheric context**, not a validation exercise. Preserve the opposite signs for point estimates, paired-range and coverage limitations, and cautious contextual comparison to the published generation sector. Close the storm-tracking route. Retain the explicit distinction between physically known synthetic references and the unknown observational source.

No original files, manuscript, Stage E, SAR or public repositories modified. Remaining non-scientific blockers include WW3 executable/configuration provenance, original data-product acquisition records, exact frozen Stage E combined-fits file and figure/Supplement packaging. This diagnostic verifies the actual merged ERA5 field sampling but does not independently certify its API acquisition details.
