# v1.0.0 — The Högås–Mörtsell Anchor, Decomposed

Final public release of the article and its reproduction package.

## Contents

- `H-M_Anchor_Decomposed_prerelease.pdf` — final article, 29 pages.
- `H-M_Anchor_Decomposed.z01` — first part of the split reproduction archive.
- `H-M_Anchor_Decomposed (1).zip` — second part of the split reproduction archive.
- `README.md` — package description and merge instructions.
- `SHA256SUMS.txt` — hashes for both parts and the merged archive.

The older `current/` tree is historical material and is not the final package.

## Verification

- ZIP entries after merging: 761.
- Manifest: 760/760 files verified.
- ZIP CRC: PASS.
- Clean unpack QA: package 141/141, editorial 65/65, language 25/25, extended 44/44, hygiene 11/11.
- Reproduction paths: 28/28.
- Common reproduction files unchanged: 720.
- Python sources parsed: 62 files, 9845 lines.
- LaTeX rebuild: RC=0, 29 pages, no unresolved references or missing citations.
- Visual QA: 29/29 pages.

## Merging

```bash
zip -s 0 "H-M_Anchor_Decomposed (1).zip" -O H-M_Anchor_Decomposed_full.zip
```

Merged archive SHA-256:

`96efc9d25956e103da3f3b96cb884e6d9ccf1fee3e65c7675fe3fe0b4c939bfd`
