#!/usr/bin/env python3
"""Same-domain independent diagnostic for theta=30, Omega_L=0.90."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import minimize, minimize_scalar

RUN_DIR = Path(__file__).resolve().parent
ROOT = RUN_DIR.parent
sys.path.insert(0, str(ROOT / "CANDIDATE_A/src"))
from core import Model
from probes import cmb

RUN_ID = "THETA30_BOUNDARY_DIAGNOSTIC_R1"
RESULT = RUN_DIR / "results/boundary_diagnostic.json"
CHECKPOINT = RUN_DIR / "results/boundary_diagnostic_checkpoint.json"
OL = 0.90
H_VALUES = [0.90, 0.92, 0.93, 0.94]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.chmod(tmp, 0o644)
    os.replace(tmp, path)


def fingerprints():
    return {"protocol_sha256": sha(RUN_DIR / "DIAGNOSTIC_PROTOCOL.md"),
            "script_sha256": sha(Path(__file__)),
            "environment_sha256": sha(RUN_DIR / "ENVIRONMENT.json")}


def main():
    started = time.time()
    fp = fingerprints()
    if RESULT.is_file():
        old = json.loads(RESULT.read_text())
        if old.get("status") == "COMPLETE" and old.get("fingerprints") == fp:
            print(RUN_ID + ": verified complete; no recomputation")
            return 0
    model = Model(theta_deg=30.0, Omega_L=OL)

    def objective(p):
        h, wb = map(float, p)
        if not (0.55 <= h <= 0.94 and 0.015 <= wb <= 0.025):
            return 1e10
        return float(cmb.chi2(cmb.vec_bimetric_m(model, h, wb)[0]))

    state = {"run_id": RUN_ID, "status": "RUNNING", "fingerprints": fp,
             "grid": None, "powell": None, "fixed_h": {}}
    if CHECKPOINT.is_file():
        old = json.loads(CHECKPOINT.read_text())
        if old.get("fingerprints") == fp:
            state.update(old)
    if state["grid"] is None:
        best, x0 = 1e10, None
        rows = []
        for h in np.linspace(0.60, 0.85, 18):
            for wb in np.linspace(0.016, 0.024, 13):
                value = objective([h, wb])
                rows.append([float(h), float(wb), value])
                if value < best:
                    best, x0 = value, [float(h), float(wb)]
        state["grid"] = {"rows": rows, "best_fun": best, "x0": x0}
        atomic_json(CHECKPOINT, state)
        print("GRID_COMPLETE", best, x0, flush=True)
    x0 = state["grid"]["x0"]
    if state["powell"] is None:
        res = minimize(objective, x0, method="Powell",
                       bounds=[(0.55, 0.94), (0.015, 0.025)],
                       options={"xtol": 1e-10, "ftol": 1e-12, "maxiter": 4000})
        state["powell"] = {"success": bool(res.success), "status": int(res.status),
                           "message": str(res.message), "h": float(res.x[0]),
                           "wb": float(res.x[1]), "chi2": float(res.fun),
                           "nit": int(res.nit), "nfev": int(res.nfev)}
        atomic_json(CHECKPOINT, state)
        print("POWELL_COMPLETE", state["powell"], flush=True)
        cmb._Y_CACHE.clear()
    for h in H_VALUES:
        key = f"{h:.2f}"
        if key in state["fixed_h"]:
            continue
        def wb_objective(wb):
            return objective([h, wb])
        res = minimize_scalar(wb_objective, bounds=(0.015, 0.025),
                              method="bounded", options={"xatol": 1e-12})
        row = {"h": h, "wb": float(res.x), "chi2": float(res.fun),
               "success": bool(res.success), "status": int(res.status),
               "nfev": int(res.nfev)}
        state["fixed_h"][key] = row
        atomic_json(CHECKPOINT, state)
        print("FIXED_H_COMPLETE", row, flush=True)
        cmb._Y_CACHE.clear()
    profile = [state["fixed_h"][f"{h:.2f}"] for h in H_VALUES]
    powell = state["powell"]
    boundary = (powell["success"] and abs(powell["h"] - 0.94) <= 1e-5
                and all(r["success"] for r in profile)
                and all(profile[i+1]["chi2"] < profile[i]["chi2"]
                        for i in range(len(profile)-1)))
    result = {"run_id": RUN_ID, "status": "COMPLETE", "success": True,
              "theta": 30.0, "Omega_L": OL, "h_bounds": [0.55, 0.94],
              "powell": powell, "fixed_h_profile": profile,
              "boundary_problem_confirmed": boundary,
              "h110_authorized_if_boundary": True,
              "elapsed_seconds": time.time() - started,
              "fingerprints": fp, "scientific_pass": False,
              "article_modified": False}
    atomic_json(RESULT, result)
    state["status"] = "COMPLETE"
    state["boundary_problem_confirmed"] = boundary
    atomic_json(CHECKPOINT, state)
    print(json.dumps({"status": "COMPLETE", "boundary_problem_confirmed": boundary,
                      "powell": powell, "fixed_h_profile": profile}, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
