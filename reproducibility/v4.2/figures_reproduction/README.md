# P3-ID figure package, 19 December 2026

- Figures 1–3 are new renderings of independently verified frozen tables, numbered to the manuscript v3.3/v4.0 plan (not the older figure-caption numbering).
- Run python plot_figures_1_to_3.py from this directory. Dependencies: Python 3, NumPy, pandas, Matplotlib (tested NumPy 2.3.5, pandas 2.2.3, Matplotlib 3.10.8). Script verifies source checksums and key numerical counts, then renders PNG, PDF and accessible SVG with descriptions. No inversions or bootstrap draws are performed.
- Figure 4 is a byte-exact copy of each format in the original frozen Stage E figure ZIP under the manuscript numbering. The PDF within the v3.3 draft differs in byte representation from this archived original (text extraction agrees in visible values); the original reproducible bundle is used here deliberately. The complete original figure ZIP includes the executable plotting script and exact source tables.
- Caption and accessibility file gives details and conditions. The ambiguous older geographical-map figure remains omitted; do not silently reintroduce it.
- Numeric data and input SHA-256 manifest included. All files are a private preparation package, not a public release.
