# GitHub transfer note

The repository contains all 87 original staging archive entries. Two of those entries are represented by numbered binary parts under `split_inputs/`, because the upload connector cannot accept their full base64 requests. The original compressed archives are not duplicated as single Git blobs.

From the `reproducibility/v4.2/` directory, run:

```sh
python3 restore_split_inputs.py
```

The script verifies every part and the concatenated original SHA-256 before creating the canonical files. It refuses to overwrite differing existing files. Then run `shasum -a 256 -c SHA256SUMS` (macOS) or `sha256sum -c SHA256SUMS` (Linux). The scientific data have not been modified; only their transfer representation has changed. The original staging ZIP in the private Library remains untouched.

Two additional large inputs already listed as separate deposits in the input manifest (E2B_prescribed_source.npz and ERA5_Pacific_20150422_20150505.nc) are not included. Public archive locations and redistribution approval are pending.
