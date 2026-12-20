# E10.2c.2E (Stage E: restricted temporal coverage) - FROZEN

Status: frozen 2026-12-18 after independent recalculation of the primary outcomes by Bro. No additional simulations, no population expansion.

## Design (as run)
- 40-realisation paired pilot: 20 at 90 deg and 20 at 180 deg bearing spread; 3 receivers at 3000/4500/6000 km.
- Scenarios: E0-original, E0-extended, E1, E2r, E3. Methods: M2 (frequency-resolved spectral time-series inversion; no inter-bin energy ratios, no directional spectra), M1-A (timing-only, known source shape; favourable reference), M1-C (timing-only, free fp and sigma_t); M1 naive and screened variants.
- Imperfect spatial prior: 6000 km search box around a prior centre offset up to +/-1500 km; observation-based initialisation; truth-free bounds.
- Implementation v2 throughout (deterministic peak operator; M1 budget 100 with automatic fallback to 400). Realisations 90 deg 0-19 and 180 deg 0-4 are verified v2 refits of the original v1 pilot; 180 deg 5-19 are the v2 continuation.

## Primary outcome: fraction of all realisations accepted and within 250 km
- M2: 200/200 realisation-scenario fits (both geometries, all five scenarios).
- 90 deg, M1 (screened): 6/20 under E0-original, E0-extended and E1; 5/20 under E2r and E3.
- 180 deg, M1-A screened: 20/20 under E0/E1, 13/20 under E2r, 15/20 under E3.
- 180 deg, M1-C screened: 19/20 under E0/E1, 13/20 under E2r, 15/20 under E3.
- At 180 deg every M1-C fit under E0-original, E0-extended and E1 was accepted; the 19/20 is geographical recovery, not acceptance.

## Secondary
- M2 within 100 km: 16/20 at 90 deg in E0/E1/E3 and 13/20 in E2r; 20/20 at 180 deg in every scenario.
- M2 median location error (accepted fits): 90 deg 47.3-60.2 km, largest under E3; 180 deg 13.8-21.7 km, largest under E2r.
- M2 median |kappa-12| 1.1-1.8; background median |log ratio| 0.01-0.02; sigma_t median abs error 0.10-0.18 h with no sigma_t at a bound.
- Paired (M2 minus screened M1, jointly accepted): M2 closer by a median 300-400 km at 90 deg and 128-157 km at 180 deg; within-250 km gain 0.70-0.75 at 90 deg; at 180 deg tied under E0/E1 (0 to 0.05) and 0.35 (E2r) / 0.25 (E3) under restricted coverage. No realisation where M1 recovered within 250 km and M2 did not.
- Paired intervals are bootstrap intervals over 20 realisations and are indicative only.

## Qualifications
- M1-C boundary solutions: sigma_t at a bound in 360 of 398 accepted M1-C fits, fp at a bound in 169. This indicates weak practical constraints on source-envelope recovery from timing alone under this setup; it does not prove structural non-identifiability. M1-C sigma_t and fp are not reported as recovered values.
- Results are for a model-matched synthetic setup with an imperfect spatial prior; they do not establish realistic source-location recovery.
- Stage B-D interpretations retain their acknowledgement of source-informed search domains and initialisation.

## Provenance
- E10_2c2E_pilot40_v2_fits.csv was re-assembled with the corrected script so that 'fields_from_v1' is filled in ('none' for the continuation; tau_h, at_bound_*, nfev, t_grid_s, t_local_s and M2 nuisance summaries except bg_ratio_med for the 25 verified realisations). Every numerical value is identical to the earlier assembled file.
- SHA-256 of every frozen input, output and script: E10_2c2E_stageE_frozen_sha256.json (computed before this record was written, so it does not include this file).
