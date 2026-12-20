# P3-ID — WW3 provenance resolution (19 December 2026)

## Verdict: strongest recoverable attribution, no rerun

The author supplied read-only terminal evidence for both surviving ST4 builds and relevant shell-history excerpts. These records strongly support the identification of build_st4_pr1 as the build selected for the E2A5 Gaussian pilot. They do not include a contemporaneously recorded executable checksum or a directly logged invocation of ww3_shel, so exact executed binary identity remains qualified.

## Evidence

- Pilot log.ww3 reports runtime WW3 7.14. Pilot grid.log includes an ST4 stress table.
- Source checkout git describe: 6.07.1-414-gc0eacbc4; commit c0eacbc48ec9076bd5353be0520eacc580712446. Author's terminal output showed no dirty marker. This describes the inspected checkout, not a contemporaneous attestation of the run.
- build_st4_pr1 ww3_grid and ww3_shel modification timestamp reported as 15 Dec 2026 17:50, prior to the pilot. Its switches are:

    NOGRB SHRD PR1 FLX0 LN1 ST4 NL1 BT0 DB0 TR0 BS0 IC0 IS0 REF0 WNT1 WNX1 CRT1 CRX1 O0 O1 O2 O3 O4 O5 O6 O7 O10 O11

- SHA-256 of surviving build_st4_pr1/bin/ww3_shel measured on 19 December 2026:

    0ca9e2fb02f947088666b03d245124088d89135a23f0cc686326dae1c7846c85

- Relevant shell-history excerpt (author supplied, relative paths shown for clarity):

    export WW3_BIN="$WW3_ROOT/source/build_st4_pr1/bin"
    cd "$WW3_ROOT/E2A5_gaussian_pilot"
    cd ~/P3-ID/WW3/E2A5_gaussian_pilot
    export WW3_BIN="$HOME/P3-ID/WW3/source/build_st4_pr1/bin"

  These commands occur after the build commands; the same explicit WW3_BIN assignment appears again later in the history. The evidence identifies the build selected in the pilot environment but cannot rule out a different executable being invoked manually. The shell history excerpt has no reliable execution timestamps for individual commands.

- Alternative initial build_st4 switches (not the supported pilot selection):

    NOGRB SHRD PR0 FLX0 LN1 ST4 NL1 BT1 DB1 TR0 BS0 IC0 IS0 REF0 WNT1 WNX1 CRT1 CRX1 O0 O1 O2 O3 O4 O5 O6 O7 O10 O11

  Current ww3_shel SHA-256 29dcd259ab6a7ac5be27aa22024fa1d3a6ba9cdb0579086a00ccca18684a8129; binary modification time reported as 15 Dec 2026 17:28. This initial build was superseded in the observed environment assignments. build_st0_pr1 modification time reported as 17 Dec 2026 21:12, later than the pilot; the pilot's log instead supports ST4.

## Suggested manuscript provenance wording

The wave-model-based source was generated using WAVEWATCH III (runtime version 7.14, as recorded in the original run log, ST4 source-term parameterisation). Surviving shell-history records associate the pilot environment with the PR1/ST4/BT0/DB0 build (full switch list and executable checksum are recorded in the provenance archive). The inspected local source checkout was at commit c0eacbc48ec9076bd5353be0520eacc580712446. The surviving executable was hashed retrospectively on 19 December 2026; no contemporaneous executable digest or exact historical invocation was recovered. Downstream analyses are independently reproducible from the archived prescribed-source and buoy-observation arrays, but exact recreation of the original WW3 field-generation step is not independently certified.

The 6.07 manual remains a documentation citation only. This note supersedes the unresolved executable-association assessment in the earlier provenance checkpoint; it does not alter or erase that historical record. No additional experiments, build commands, original input changes, or public uploads were performed.
