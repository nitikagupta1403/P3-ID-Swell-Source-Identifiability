# P3-ID — Swell-source reconstruction

**Beyond Statistical Fit: Physical Interpretation of Single-Buoy Ocean Swell Source Reconstructions**

Author: Nitika Gupta (Independent researcher, Hyderabad, India). Target journal: Progress in Oceanography.

This is the private working repository for the v4.2 reproducibility evidence. The scientific scope is frozen. This is not a public release, journal submission or DOI deposit.

## Reproducibility evidence

- [Evidence README](reproducibility/v4.2/README.md)
- [Diagnostic scripts, archived results and reports](reproducibility/v4.2/diagnostics/)
- [Numerical inputs](reproducibility/v4.2/diagnostic_inputs/)
- [Frozen Stage E files](reproducibility/v4.2/stage_e/)
- [Figure reproduction and accessibility](reproducibility/v4.2/figures_reproduction/)
- [WW3 provenance](reproducibility/v4.2/provenance/WW3.md)
- [Frozen input manifest](reproducibility/v4.2/input_manifest.csv)
- [Release readiness](reproducibility/v4.2/Release_readiness.md)

## Restore and verify

Two compressed diagnostic inputs are stored in numbered binary parts because of a transfer-size restriction. To restore the original, byte-exact archives, run:

```sh
cd reproducibility/v4.2
python3 restore_split_inputs.py
shasum -a 256 -c SHA256SUMS
```

On Linux use `sha256sum -c SHA256SUMS` instead. See [transfer details](reproducibility/v4.2/TRANSFER_README.md). Two additional large files already excluded from the original staging ZIP require separate, authorised archive deposit; see the input manifest. The staged evidence supports existing-data diagnostics and figures, not a certification of full end-to-end model-field regeneration.

## Release status

Keep private until the author approves public release, decides code/data licences, confirms data redistribution rights and completes the persistent archive citation. The historical P3-ID repository remains unchanged. No new experiments were run.
