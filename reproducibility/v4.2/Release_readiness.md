# P3-ID — GitHub release readiness
20 December 2026

**Decision: staged, not ready for public release.**

Live repository: https://github.com/nitikagupta1403/P3-ID (private, main).
The recursive Git tree is complete: 35 tracked blobs, including 25 actual figure files, 8 manuscript sections/versions, README and one .gitkeep. No analysis scripts or numerical inputs appeared in the tree. No changes were made to the repository.

## Staging verification

| Item | Result |
| --- | --- |
| Four diagnostic input manifests, unique input filenames | 15/15 SHA-256 matches |
| Stage E frozen manifest | 16/16 SHA-256 matches |
| Diagnostic inputs included | 13/15 |
| Large inputs matched, excluded from staging ZIP | 2/15 |
| Four figure package | included, preserved; no fresh render |
| WW3 provenance | included, qualified |
| New scientific calculations | none |

Separate large files: E2B_prescribed_source.npz (160,647,424 bytes), ERA5_Pacific_20150422_20150505.nc (138,469,144 bytes; exact bytes recovered from the (2) archive). The exact digests and canonical paths are in input_manifest.csv.

The original Stage E combined-fit recovery has already resolved the previous checksum discrepancy; this pass verifies all 16 actual files rather than relying on the recovery report alone.

## Remaining release gates

- Decide licenses and permissible redistribution; identify permanent storage for the two large files. No license has been chosen on the author's behalf.
- Complete the original-workflow archive mapping and supplementary coverage record reference. A title search did not locate the referenced E10_2c2E_E2r_coverage_vs_E9.csv. No claim of exact full end-to-end regeneration is made. No new simulation is required to address missing metadata.
- Author approval to stage privately; inspect existing repository history before any public change. Preserve all prior versions.
- Obtain Zenodo DOI only after public release approval and update manuscript thereafter.

The staged files and their checksums are a private review package, not a public deposit. Final journal layout, accessibility at print size, CRediT roles and submission exclusivity also remain pending.
