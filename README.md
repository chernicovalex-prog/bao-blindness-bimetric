# The Högås–Mörtsell Anchor, Decomposed

**Current public prerelease — November 2026.**  
**Research preview; not peer reviewed.**

## Read the current work

**[H-M_Anchor_Decomposed_prerelease.pdf](H-M_Anchor_Decomposed_prerelease.pdf)** is the current reading copy of *The Högås–Mörtsell Anchor, Decomposed: A Per-Probe Analysis of the Bimetric Cosmological Benchmark* by Aleksandr Chernikov.

The manuscript decomposes the bimetric benchmark across DESI DR2 BAO, Pantheon+ supernovae and a conditional compressed-CMB background diagnostic, and examines a scalar gradient-instability diagnostic. A good background fit is not presented as proof of viability or model preference.

The compressed-CMB transfer is conditional on its stated GR-calibrated convention. A full perturbation-level bimetric CMB calculation and a full reconstruction of every H&M convention are outside this prerelease.

## Repository layout

- [`current/`](current/README.md) — current LaTeX sources, Python implementation, declared outputs and reproduction instructions.
- [`archive/`](archive/README.md) — historical articles and code, separated by exact version and by article–code pairing.
- [`CITATION.cff`](CITATION.cff) — citation metadata for the current public prerelease.
- [`SHA256SUMS.txt`](SHA256SUMS.txt) — checksums for the principal public artifacts.

The current public entry point deliberately carries no internal revision number. PDF is the maintained reading format; no DOCX export is maintained.

## Scientific status

This is a reproducible research preview, not a claim of final scientific acceptance. Numerical assertions and figure checks support the declared computational package; they do not replace scientific review.

## License and data

Code is released under the MIT License. DESI DR2 BAO and Pantheon+ inputs retain their original terms. Large Pantheon+ files are fetched from the official public release by a SHA-256-pinned downloader rather than duplicated in Git. No credentials, internal diaries or working journals are included in the current package.
