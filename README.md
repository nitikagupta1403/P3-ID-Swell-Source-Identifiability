# P3-ID — Swell-source reconstruction

**Beyond Statistical Fit: Physical Interpretation of Single-Buoy Ocean Swell Source Reconstructions**

Author: Nitika Gupta (Independent researcher, Hyderabad, India). Target journal: Progress in Oceanography.

This is the public companion repository for the v4.2 reproducibility evidence. The scientific scope is frozen. The archived dataset and code are published on Zenodo (21 December 2026), version 4.2: [https://doi.org/10.5281/zenodo.25439643](https://doi.org/10.5281/zenodo.25439643). Publication of this evidence is not publication or acceptance of the manuscript.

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

On Linux use `sha256sum -c SHA256SUMS` instead. See [transfer details](reproducibility/v4.2/TRANSFER_README.md). Two additional large inputs excluded from the original staging ZIP are listed as separate files in the Zenodo deposit; see the input manifest. Read the archive's README, LICENSE-CODE.txt, LICENSE-DATA.md and THIRD_PARTY_NOTICES.md for scope, permissions and attribution. The staged evidence supports existing-data diagnostics and figures, not a certification of full end-to-end model-field regeneration.

## Release status

Public companion repository and versioned Zenodo archive. Earlier staging documents are preserved as historical records; their private-release instructions are superseded by this release note. Original code is MIT-licensed and original numerical results and documentation are CC BY 4.0 as described in the deposit; third-party terms are retained. The historical P3-ID repository remains unchanged. No new experiments were run.
