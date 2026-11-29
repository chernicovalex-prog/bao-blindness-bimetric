# Current public prerelease

This directory contains the current source and reproduction snapshot for *The Högås–Mörtsell Anchor, Decomposed: A Per-Probe Analysis of the Bimetric Cosmological Benchmark*.

**Status:** public research preview, not peer reviewed. No final scientific acceptance is claimed.

## Entry points

- [`../H-M_Anchor_Decomposed_prerelease.pdf`](../H-M_Anchor_Decomposed_prerelease.pdf) — current 28-page reading copy.
- `01_Statya/` — standalone LaTeX source, bibliography, `main.bbl` and vector figures.
- `reproduction/CANDIDATE_A/` — main staged Python pipeline, public input data and declared outputs.
- `reproduction/` — independent background, root, anchor, continuous-lambda and scalar-update modules used by the staged route.
- `reproduction/CANDIDATE_A/DATA_PROVENANCE.md` — data provenance and redistribution boundaries.
- `MANIFEST.sha256` — SHA-256 manifest of this current snapshot.

## Build the article

With Tectonic installed:

```bash
cd current/01_Statya
tectonic --keep-intermediates --keep-logs main.tex
```

The supplied `main.bbl` makes the source package self-contained for bibliography processing.

## Reproduce the numerical pipeline

From the repository root:

```bash
bash current/run_all.sh
```

The wrapper downloads the official public Pantheon+ table and covariance, verifies the reviewed covariance SHA-256, installs the Python requirements and invokes the staged pipeline. The DESI DR2 BAO mean vector and covariance are included as small public text inputs.

The full route is staged and checkpointed; it is not claimed to be a short or monolithic run. Individual stages may take substantial time. Timeout or an incomplete run is neither PASS nor scientific FAIL. The supplied declared outputs allow inspection without rerunning the pipeline.

Required final markers for a full local reproduction are `ALL CHECKS PASSED` and 119/119 figure assertions. These are computational checks, not a substitute for scientific review.

## Scope and exclusions

The package distinguishes the composite per-probe statistic from the focused joint comparator and treats compressed CMB as a conditional background-level diagnostic. It does not include MCMC, a new Boltzmann code, DOCX export, internal working journals, execution debris or blind-isolation material.

Earlier public versions are under [`../archive/`](../archive/README.md). In particular, `r28-review` is a previous snapshot of this article line and is distinct from the older `v28.0` *BAO Blindness* manuscript.
