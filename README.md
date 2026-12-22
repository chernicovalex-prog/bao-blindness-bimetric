# The Högås–Mörtsell Anchor, Decomposed — version 1.1.1

Edited article and corrected reproduction package. Scientific numerical results and numerical algorithms are unchanged.

## Current public release

- GitHub: [`v1.1.1`](https://github.com/chernicovalex-prog/bao-blindness-bimetric/releases/tag/v1.1.1) — accepted Gravcos journal package.
- Zenodo: [`10.5281/zenodo.25543358`](https://doi.org/10.5281/zenodo.25543358) — linked version v1.1.1.
- Status: **PREPARED FOR SUBMISSION — NOT YET SUBMITTED**; no submission ID exists.

## Previous full reproduction bundle (v1.1.0)

- `H-M_Anchor_Decomposed_v1.1.pdf` — edited article, 30 pages.
- `H-M_Anchor_Decomposed_v1.1.zip` — complete article and reproduction bundle in one archive; no split parts are required.
- `H-M_Anchor_Decomposed_v1.1_arxiv_source.zip` — LaTeX source, bibliography and figures.

These notes and the linked v1.1.0 files belong to the previous full reproduction release. They are preserved for history and do not describe the current v1.1.1 journal package. The older `current/` tree and the v1.0.0 release are also historical material.

## Gravcos submission package — prepared, not submitted

The separate `submission/Gravcos/` directory contains the accepted journal-oriented manuscript, its minimal editable source and figure set, Online Resource 1 and the final cover letter. It does not replace the complete v1.1 reproduction bundle.

- `Gravcos_A_v1.1_journal_submission.zip` — 46-file journal package; main PDF 16 pages and Online Resource 9 A4 pages.
- SHA-256: `b5ab3e9785689425c2ac80bd6fce60b8413c949c9ee06736a6c82782bc78a93f`.
- `SUBMISSION_STATUS.md` — `PREPARED FOR SUBMISSION — NOT YET SUBMITTED`; no submission ID exists.
- `Cover_Letter_Gravcos.pdf` and `.md` — full GitHub/Zenodo disclosure, both existing DOI and their MIT licensing terms.

The journal package was cleanly compiled and visually checked. Text, sources and figures match the accepted v10 editorial version. Times New Roman is embedded in the PDFs; no proprietary font files are distributed.

## Verification

- Clean-unpack package QA: 142/142 PASS.
- Editorial QA: 65/65 PASS.
- Language QA: 25/25 PASS.
- Extended review QA: 44/44 PASS.
- Figure 4: 19/19 PASS.
- ZIP CRC and all 763 manifest hashes: PASS.
- 734 inherited files are byte-identical to v1.0.0; three required scalar-evidence files were added.
- Journal package: clean compilation RC=0/0, no overfull/underfull or unresolved references, ZIP CRC PASS and identical text after unpacking.
- Public release v1.1.1: all six release assets were independently downloaded and their SHA-256 values matched.

## Using the previous full bundle (v1.1.0)

Download `H-M_Anchor_Decomposed_v1.1.zip` and unpack it directly for the previous full reproduction bundle. No merge command is needed. To rebuild the earlier article, run `tectonic main.tex` in `article/source/`. The numerical reproduction route is documented in `reproduction/CANDIDATE_A/README.md`.

For the current journal submission route, use `submission/Gravcos/BUILD.md` inside the journal ZIP and read `submission/Gravcos/SUBMISSION_STATUS.md` before any external status update.
