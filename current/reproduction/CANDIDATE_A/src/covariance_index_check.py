#!/usr/bin/env python3
"""Verify Pantheon+ principal-submatrix indices and ordering."""
import hashlib
import json
import os
import pathlib
import sys
from datetime import datetime, timezone

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from probes import sne


def sha(path):
    h = hashlib.sha256()
    with pathlib.Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def main():
    sne.load_pantheon()
    mask = sne.DF["zHD"] > 0.01
    indices = np.flatnonzero(mask)
    selected = sne.DF["COV_FULL"][np.ix_(mask, mask)]
    direct = sne.DF["COV_FULL"][np.ix_(indices, indices)]
    checks = {
        "n_total_1701": len(mask) == 1701,
        "n_selected_1590": len(indices) == 1590,
        "indices_strictly_increasing": bool(np.all(np.diff(indices) > 0)),
        "indices_unique": len(np.unique(indices)) == len(indices),
        "indices_in_bounds": bool(indices.min() >= 0 and indices.max() < len(mask)),
        "selected_shape": selected.shape == (1590, 1590),
        "same_as_direct_indexing": bool(np.array_equal(selected, direct)),
        "diagonal_matches_original": bool(np.allclose(np.diag(selected), np.diag(direct), rtol=0, atol=0)),
        "selected_symmetric": bool(np.allclose(selected, selected.T, rtol=0, atol=0)),
    }
    payload = {
        "schema": "COVARIANCE_INDEX_CHECK_V1", "status": "COMPLETE_COVARIANCE_INDEX_CHECK",
        "scientific_pass": False,
        "command": "python3 covariance_index_check.py",
        "n_total": int(len(mask)), "n_selected": int(len(indices)),
        "first_ten_indices": indices[:10].tolist(), "last_ten_indices": indices[-10:].tolist(),
        "selected_covariance_sha256": hashlib.sha256(selected.tobytes()).hexdigest(),
        "checks": checks, "all_checks_true": all(checks.values()),
        "source_sha256": {
            "src/covariance_index_check.py": sha(pathlib.Path(__file__).resolve()),
            "src/probes/sne.py": sha(HERE / "probes/sne.py"),
            "data/Pantheon+SH0ES.dat": sha(HERE.parent / "data/Pantheon+SH0ES.dat"),
            "data/Pantheon+SH0ES_STAT+SYS.cov": sha(HERE.parent / "data/Pantheon+SH0ES_STAT+SYS.cov"),
        },
        "completed_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(HERE.parent / "results/covariance_index_check.json", payload)
    print(json.dumps(payload, indent=2))
    return 0 if payload["all_checks_true"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
