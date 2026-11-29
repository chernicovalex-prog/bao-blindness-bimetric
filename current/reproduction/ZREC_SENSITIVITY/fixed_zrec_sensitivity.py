#!/usr/bin/env python3
"""Paired fixed/fitted-z_rec sensitivity with resumable atomic fit checkpoints."""
from __future__ import annotations

import concurrent.futures
import hashlib
import json
import os
import pathlib
import platform
import sys
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
PROJECT = HERE.parents[3]
CODE_ROOT = HERE.parent / "CANDIDATE_A"
SRC = CODE_ROOT / "src"
RESULTS = HERE / "results"
CHECKPOINTS = HERE / "checkpoints"
EVIDENCE = HERE / "evidence"
TASKS = ("reference_fitted", "bimetric_fitted", "reference_fixed", "bimetric_fixed")
FINGERPRINT_SCHEMA = "ZREC_PAIRED_SENSITIVITY_V1"


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fingerprint() -> dict:
    return {
        "schema": FINGERPRINT_SCHEMA,
        "cmb_py_sha256": sha256(SRC / "probes/cmb.py"),
        "core_py_sha256": sha256(SRC / "core.py"),
        "driver_sha256": sha256(pathlib.Path(__file__).resolve()),
        "data_vector_sha256": hashlib.sha256(
            __import__("numpy").asarray([1.7504, 301.77, 0.022371], dtype=float).tobytes()
        ).hexdigest(),
        "covariance_sha256": hashlib.sha256(
            __import__("numpy").asarray(
                [[1559.83, -1325.41, -36.45],
                 [-1325.41, 714691.80, 269.77],
                 [-36.45, 269.77, 2.10]], dtype=float
            ).tobytes()
        ).hexdigest(),
    }


def valid_checkpoint(task: str) -> dict | None:
    path = CHECKPOINTS / f"{task}.json"
    if not path.exists():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None
    if not payload.get("complete") or payload.get("task") != task:
        return None
    if payload.get("fingerprint") != fingerprint():
        return None
    return payload


def atomic_json(path: pathlib.Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def fit_one(task: str) -> dict:
    existing = valid_checkpoint(task)
    if existing is not None:
        print(f"RESUME_SKIP {task}", flush=True)
        return existing

    import numpy as np
    sys.path.insert(0, str(SRC))
    from probes import cmb

    fitted_hs = cmb.z_star_hs

    def fixed_hs(wb, wm, h):
        return 1090.0

    protocol = "fitted" if task.endswith("fitted") else "fixed"
    cmb.z_star_hs = fitted_hs if protocol == "fitted" else fixed_hs

    if task.startswith("reference"):
        chi2, params = cmb.fit_lcdm_reference()
        wm, h, wb = map(float, params)
        zrec = float(fitted_hs(wb, wm + cmb.OMEGA_NU, h)) if protocol == "fitted" else 1090.0
        result = {
            "model": "flat_LCDM_reference",
            "chi2": float(chi2),
            "omega_m_physical": wm,
            "h": h,
            "omega_b": wb,
            "z_rec": zrec,
        }
    else:
        chi2, h, wb, Om, vec = cmb.fit_bimetric(6.1, r_map="quartic")
        zrec = float(fitted_hs(wb, Om * h ** 2 + cmb.OMEGA_NU, h)) if protocol == "fitted" else 1090.0
        result = {
            "model": "bimetric_benchmark_lambda0",
            "theta_deg": 6.1,
            "Omega_L": 0.699,
            "chi2": float(chi2),
            "h": float(h),
            "omega_b": float(wb),
            "Omega_m_closure": float(Om),
            "z_rec": zrec,
            "R": float(vec[0]),
            "ell_a": float(vec[1]),
        }

    if not np.isfinite(result["chi2"]):
        raise RuntimeError(f"non-finite chi2 for {task}")

    payload = {
        "complete": True,
        "task": task,
        "protocol": protocol,
        "fingerprint": fingerprint(),
        "result": result,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(CHECKPOINTS / f"{task}.json", payload)
    print(f"CHECKPOINT_COMPLETE {task} chi2={result['chi2']:.17g}", flush=True)
    return payload


def environment_record() -> dict:
    import numpy
    import scipy
    return {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "machine": platform.machine(),
        "workers": 3,
        "thread_env": {k: os.environ.get(k) for k in (
            "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")},
        "code_root": str(CODE_ROOT),
        "cmb_py_sha256": sha256(SRC / "probes/cmb.py"),
        "core_py_sha256": sha256(SRC / "core.py"),
        "driver_sha256": sha256(pathlib.Path(__file__).resolve()),
        "protocol_sha256": sha256(HERE / "PROTOCOL.md"),
    }


def main() -> None:
    for directory in (RESULTS, CHECKPOINTS, EVIDENCE):
        directory.mkdir(parents=True, exist_ok=True)
    atomic_json(EVIDENCE / "environment.json", environment_record())

    outputs = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
        futures = {pool.submit(fit_one, task): task for task in TASKS}
        for future in concurrent.futures.as_completed(futures):
            task = futures[future]
            outputs[task] = future.result()

    missing = [task for task in TASKS if task not in outputs or not outputs[task].get("complete")]
    if missing:
        raise RuntimeError(f"RUN_INCOMPLETE missing={missing}")

    ref_fit = outputs["reference_fitted"]["result"]
    bim_fit = outputs["bimetric_fitted"]["result"]
    ref_fixed = outputs["reference_fixed"]["result"]
    bim_fixed = outputs["bimetric_fixed"]["result"]

    fitted_delta = bim_fit["chi2"] - ref_fit["chi2"]
    fixed_delta = bim_fixed["chi2"] - ref_fixed["chi2"]

    summary = json.loads((CODE_ROOT / "results/summary.json").read_text(encoding="utf-8"))
    regression = {
        "fitted_bimetric_chi2_matches_saved": abs(
            bim_fit["chi2"] - summary["cmb_scan"]["6.1"]["chi2"]) < 1e-8,
        "fitted_reference_chi2_matches_saved": abs(
            ref_fit["chi2"] - summary["cmb_ref_chi2"]) < 1e-10,
        "fitted_bimetric_h_matches_saved": abs(
            bim_fit["h"] - summary["cmb_scan"]["6.1"]["h"]) < 1e-9,
        "fitted_bimetric_omega_b_matches_saved": abs(
            bim_fit["omega_b"] - summary["cmb_scan"]["6.1"]["wb"]) < 1e-9,
    }

    final = {
        "schema": FINGERPRINT_SCHEMA,
        "status": "COMPLETE_PAIRED_SENSITIVITY",
        "complete": True,
        "scientific_pass": False,
        "scope": "Same published Bansal-Huterer vector/covariance; only model-side z_rec rule changes.",
        "not_reproduced": "Bansal-Huterer CAMB-recomputed means/covariance without fixed z_star.",
        "workers": 3,
        "checkpoints": {task: outputs[task] for task in TASKS},
        "comparison": {
            "fitted": {"delta_chi2_bimetric_minus_reference": fitted_delta},
            "fixed": {"delta_chi2_bimetric_minus_reference": fixed_delta},
            "fixed_minus_fitted": {
                "reference_chi2": ref_fixed["chi2"] - ref_fit["chi2"],
                "bimetric_chi2": bim_fixed["chi2"] - bim_fit["chi2"],
                "delta_chi2": fixed_delta - fitted_delta,
                "bimetric_h": bim_fixed["h"] - bim_fit["h"],
                "bimetric_omega_b": bim_fixed["omega_b"] - bim_fit["omega_b"],
                "bimetric_Omega_m_closure": bim_fixed["Omega_m_closure"] - bim_fit["Omega_m_closure"],
                "bimetric_R": bim_fixed["R"] - bim_fit["R"],
                "bimetric_ell_a": bim_fixed["ell_a"] - bim_fit["ell_a"],
            },
        },
        "fitted_regression": regression,
        "all_fitted_regressions_true": all(regression.values()),
        "fingerprint": fingerprint(),
        "completed_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(RESULTS / "zrec_sensitivity.json", final)
    print(json.dumps({
        "status": final["status"],
        "fitted_delta_chi2": fitted_delta,
        "fixed_delta_chi2": fixed_delta,
        "fixed_minus_fitted_delta_chi2": fixed_delta - fitted_delta,
        "all_fitted_regressions_true": final["all_fitted_regressions_true"],
        "output": str(RESULTS / "zrec_sensitivity.json"),
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
