# Version 1.1 — The Högås–Mörtsell Anchor, Decomposed

This release contains an edited article and a corrected reproduction package. Scientific numerical results and numerical algorithms are unchanged.

## Editorial changes

- Clarified that the benchmark originates in the headline Pantheon+ branch of Högås–Mörtsell 2025, without identifying it with an unpublished joint MAP vector.
- Explained that the DESI/Pantheon+/compressed-CMB products are inherited from H&M; the work examines the assumptions involved in transferring the GR-calibrated compression to a bimetric background.
- Added an explicit map of per-probe Δχ², composite S, focused joint Δχ² and H&M Δχ²_MAP.
- Introduced the CMB transfer parameter λ before the numerical results and clarified the physical baseline and its alternative.
- Limited the primary SNe conclusions to the Pantheon+ branch and clarified redshift-cut sensitivity.
- Reduced secondary numerical detail, excessive precision and repetition; improved captions and the near-GR annotation in Figure 4.
- Added direct GitHub and Zenodo links to Data and code availability.

## Code and package corrections

- Corrected the Figure 4 annotation without changing its numerical content; all 19 assertions pass.
- Updated textual QA assertions to the edited article without weakening numerical gates.
- Corrected the stale sidecar hash of the v1.0.0 archive.
- Replaced the error-prone split packaging with one complete ZIP; no second part or merge command is needed.
- Added the three small `SCALAR_EXTERNAL_GLM` files required by the package verifier but absent from the v1.0.0 ZIP.

## Files

- `H-M_Anchor_Decomposed_v1.1.pdf` — edited article, 30 pages.
- `H-M_Anchor_Decomposed_v1.1_arxiv_source.zip` — LaTeX source, bibliography and figures.
- `H-M_Anchor_Decomposed_v1.1.zip` — complete article and reproduction package.

## Verification

- Clean-unpack package QA: 142/142 PASS.
- Editorial QA: 65/65 PASS.
- Language QA: 25/25 PASS.
- Extended review QA: 44/44 PASS.
- Figure 4: 19/19 PASS.
- ZIP CRC and all 763 manifest hashes: PASS.
- 734 inherited files are byte-identical to v1.0.0; three required scalar-evidence files were added.

The earlier v1.0.0 release remains available as the historical version.
