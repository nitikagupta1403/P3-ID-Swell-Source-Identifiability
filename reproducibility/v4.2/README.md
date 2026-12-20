# P3-ID — v4.2 reproducibility staging candidate

20 December 2026. **Private author review only. Not a release, DOI deposit, or certification of end-to-end regeneration.**

Paper: Beyond Statistical Fit: Physical Interpretation of Single-Buoy Ocean Swell Source Reconstructions.

## What's here

- `diagnostics/`: four previously verified existing-data analyses, with their saved outputs and reports.
- `diagnostic_inputs/`: 13 of the 15 distinct input files identified in the four diagnostic records. The two remaining files have been recovered and matched locally but are not duplicated here because they exceed ordinary GitHub file size limits. Deposit them separately after permission/rights review; place them at the paths in `input_manifest.csv` before running the relevant diagnostics.
- `stage_e/`: all 16 frozen manifest entries, matched exactly by SHA-256, with original filenames restored. The recovered combined-fit file matches the frozen digest; the archived bootstrap cell is preserved as a historical notebook fragment and is not standalone.
- `figures_reproduction/`: the approved figure package with plotting scripts, inputs, captions, alternative text and long descriptions. Figure 4's original package is retained under source/.
- `provenance/`: qualified WW3 provenance (retrospective executable hash, not an exact historical invocation).
- `repository_snapshot.json`: read-only live GitHub inventory at tree SHA 68bf758af11f53ebfef8eda3db72a438655fe865.
- `input_manifest.csv`: canonical filenames, frozen digests, packaging status and matched local filenames. `SHA256SUMS` covers the staged files.

## Checking and using the archive

Run from this directory; use a disposable output location to avoid affecting the preserved records. On macOS use `shasum -a 256 -c SHA256SUMS` (or Linux `sha256sum -c SHA256SUMS`). The diagnostic scripts use Python 3, NumPy, pandas; the Pacific diagnostic also requires a system NetCDF C library. Stage E code imports SciPy; plotting uses Matplotlib. The original figure package records its tested library versions. This stage has not exercised a new environment or rerun scientific computations.

Examples, after restoring the two large inputs with their exact checksums as appropriate:

```sh
python diagnostics/Interpolation_Diagnostics/P3-ID_E7_interpolation_diagnostics.py --input-dir diagnostic_inputs --output-dir scratch_outputs/interpolation
python diagnostics/Geographical_Diagnostics/P3-ID_E7_Geographical_Diagnostics.py --input-dir diagnostic_inputs --output-dir scratch_outputs/geography
python diagnostics/Continuous_Displacement/P3-ID_E7_Continuous_Displacement.py --input-dir diagnostic_inputs --output-dir scratch_outputs/displacement
python diagnostics/Pacific_Atmospheric_Diagnostics/P3-ID_E7_Pacific_Atmospheric_Diagnostics.py --input-dir diagnostic_inputs --output-dir scratch_outputs/pacific
python figures_reproduction/plot_figures_1_to_3.py --output-dir scratch_outputs/figures
```

Figure 4 reproduction instructions are inside the original nested source ZIP. Stage E assembly can be reviewed from the frozen scripts and CSVs; any execution should be in a copy, not over the frozen files. No new inversions or bootstrap resampling are authorized by this staging step.

## Before a public release

1. Place this bundle in a new directory (suggested `reproducibility/v4.2/`) on the private repository, preserving all existing manuscript and figure versions; do not publish yet.
2. Resolve code/data licensing and data redistribution rights, especially ERA5 derivative material. Record the precise NDBC and ERA5 dataset links and original access-date uncertainty. The two large inputs must have stable, authorized public download locations or documented acquisition procedures that do not promise byte identity for redownloads.
3. Recover original simulation/propagation, ridge-selection and bootstrap workflow source and inputs as needed for the claims of end-to-end reproduction; map the already recovered Library archives to the public inventory. The code and data in this staging package support downstream diagnostics, not independent regeneration of all experiments. The separate E10_2c2E_E2r_coverage_vs_E9.csv referenced in Supplement S2 was not located in the exact-title search; the 37 placement pairs are available in the frozen code and Supplement. Resolve the citation or supply that file. The archived Stage E bootstrap cell depends on prior notebook definitions.
4. After author approval, choose public code/data licenses, add the final README/citation/metadata, check public content (including earlier Git history, manuscript versions and any personal information), deposit large data and the final reproducibility snapshot to the appropriate repository. Obtain an archive DOI, then update manuscript availability language.
5. Keep the manuscript author-review version separate. No submission, publication or new experiments have been performed here.

The original NDBC archives, WW3 build identity at time of run, full raw controlled-spectrum regeneration and historic retrieval dates are not independently certified by this package. The earlier frozen numerical results and the approved manuscript are unchanged.
