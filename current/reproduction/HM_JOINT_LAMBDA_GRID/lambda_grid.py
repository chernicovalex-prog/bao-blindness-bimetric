#!/usr/bin/env python3
"""Lambda-grid sign map with per-start checkpoints and root brackets."""
from __future__ import annotations
import concurrent.futures
import hashlib
import json
import os
import pathlib
import platform
import sys
import time
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "HM_JOINT_BRIDGE"))
import hm_joint_bridge as H
import numpy as np
from scipy.optimize import minimize

RESULTS = HERE / "results"
PROGRESS = HERE / "progress"
EVIDENCE = HERE / "evidence"
SCHEMA = "HM_LAMBDA_GRID_V1"
LCDM = 1226.716102033954
GRID = [0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]
START_A = [0.6898920186463691, 0.022369155890299253, 0.7025754275401717, 6.823836060595607]
START_B = [0.684232560719271, 0.022511475560843153, 0.6969106980488149, 2.0]
START_C = [0.6870, 0.02236, 0.699, 6.1]


def sha(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fingerprint() -> dict:
    return {"schema": SCHEMA, "source_sha256": H.source_signature(),
            "data_sha256": H.data_signature(),
            "driver_sha256": sha(pathlib.Path(__file__).resolve()),
            "protocol_sha256": sha(HERE / "PROTOCOL.md")}


def atomic_json(path: pathlib.Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def configure(lam: float) -> None:
    original = getattr(H.C, "_lambda_grid_original_vec", H.C.vec_bimetric_m)
    H.C._lambda_grid_original_vec = original

    def mapped(model, h, wb, placeholder):
        if placeholder != "quartic":
            raise ValueError("lambda-grid wrapper expects quartic placeholder")
        return original(model, h, wb, float(lam))

    H.C.vec_bimetric_m = mapped


def run_start(task: str, lam: float, start: list[float], fixed: bool) -> dict:
    path = PROGRESS / f"{task}.json"
    fp = fingerprint()
    x0 = np.asarray(start, dtype=float)
    note = None
    if path.exists():
        try:
            old = json.loads(path.read_text())
        except Exception:
            old = {}
        if old.get("fingerprint") != fp or old.get("task") != task:
            raise RuntimeError(f"checkpoint identity mismatch {task}")
        if old.get("complete") and old.get("record", {}).get("success"):
            print(f"RESUME_SKIP {task}", flush=True)
            return old["record"]
        if old.get("best_x") is not None:
            x0 = np.asarray(old["best_x"], dtype=float)
            note = "fresh simplex from best; no exact optimizer-state restoration"
    configure(lam)
    pipe = H.JointPipeline()
    state = {"evaluations": 0, "best_x": None, "best_fun": np.inf}
    t0 = time.time()

    def save(complete=False, record=None):
        atomic_json(path, {"task": task, "lambda": lam, "fixed_benchmark": fixed,
                           "fingerprint": fp, "original_start": start,
                           "active_start": x0.tolist(), "resume_note": note,
                           "evaluations": state["evaluations"], "best_x": state["best_x"],
                           "best_fun": state["best_fun"], "elapsed_seconds": time.time() - t0,
                           "complete": complete, "record": record})

    def objective(p):
        full = np.array([p[0], p[1], 0.699, 6.1]) if fixed else np.asarray(p, dtype=float)
        if not H.valid_bim(full):
            value = 1e10
        else:
            try:
                value = pipe.bimetric(full, mfp=25.0)["total"]
            except (ValueError, FloatingPointError):
                value = 1e10
        state["evaluations"] += 1
        if np.isfinite(value) and value < state["best_fun"]:
            state["best_x"] = np.asarray(p, dtype=float).tolist()
            state["best_fun"] = float(value)
        if state["evaluations"] % 20 == 0:
            save()
        return value

    res = minimize(objective, x0, method="Nelder-Mead",
                   options={"xatol": 1e-8, "fatol": 1e-9, "maxiter": 700})
    evaluation_x = [float(res.x[0]), float(res.x[1]), 0.699, 6.1] if fixed else res.x.tolist()
    record = {"task": task, "lambda": lam, "original_start": start,
              "start": x0.tolist(), "x": res.x.tolist(), "evaluation_x": evaluation_x,
              "fixed_benchmark": fixed, "fun": float(res.fun), "success": bool(res.success),
              "status": int(res.status), "message": str(res.message),
              "nit": int(res.nit), "nfev": int(res.nfev), "seconds": time.time() - t0,
              "resume_note": note,
              "result": pipe.bimetric(np.asarray(evaluation_x, dtype=float), mfp=25.0)}
    save(complete=True, record=record)
    print(f"COMPLETE {task} success={record['success']} fun={record['fun']:.12g} "
          f"nfev={record['nfev']} seconds={record['seconds']:.2f}", flush=True)
    return record


def run_many(specs: list[tuple]) -> dict:
    records = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
        futures = {pool.submit(run_start, *spec): spec[0] for spec in specs}
        for future in concurrent.futures.as_completed(futures):
            task = futures[future]
            records[task] = future.result()
    return records


def best(records: list[dict]) -> dict:
    good = [r for r in records if r.get("success")]
    if not good:
        raise RuntimeError("no converged runs")
    return min(good, key=lambda r: r["fun"])


def row(kind: str, lam: float, records: list[dict]) -> dict:
    b = best(records)
    r = b["result"]
    return {"kind": kind, "lambda": lam, "total_chi2": r["total"],
            "delta_chi2": r["total"] - LCDM, "best": b,
            "n_success": len([x for x in records if x["success"]]),
            "n_runs": len(records)}


def evaluate(kind: str, lam: float, starts: list[list[float]]) -> dict:
    fixed = kind == "benchmark"
    specs = [(f"{kind}_l{lam:.6f}_s{i}", lam, start, fixed)
             for i, start in enumerate(starts)]
    records = run_many(specs)
    result = row(kind, lam, list(records.values()))
    atomic_json(RESULTS / f"{kind}_l{lam:.6f}.json",
                {"row": result, "fingerprint": fingerprint()})
    return result


def brackets(rows: list[dict]) -> list[tuple[dict, dict]]:
    rows = sorted(rows, key=lambda r: r["lambda"])
    out = []
    for left, right in zip(rows, rows[1:]):
        if left["delta_chi2"] == 0 or left["delta_chi2"] * right["delta_chi2"] < 0:
            out.append((left, right))
    return out


def refine(kind: str, left: dict, right: dict) -> dict:
    if left["delta_chi2"] == 0:
        return {"kind": kind, "root_lambda": left["lambda"], "left": left, "right": right,
                "evaluations": [], "exact_zero": True}
    if right["delta_chi2"] == 0:
        return {"kind": kind, "root_lambda": right["lambda"], "left": left, "right": right,
                "evaluations": [], "exact_zero": True}
    evaluations = []
    while right["lambda"] - left["lambda"] > 0.01:
        mid = (left["lambda"] + right["lambda"]) / 2
        starts = [left["best"]["x"], right["best"]["x"]]
        if kind == "optimum":
            starts.extend([START_A, START_B])
        result = evaluate(kind, mid, starts)
        evaluations.append(result)
        print(f"ROOT_MID {kind} lambda={mid:.6f} delta={result['delta_chi2']:.12g}", flush=True)
        if result["delta_chi2"] == 0:
            return {"kind": kind, "root_lambda": mid, "left": left, "right": result,
                    "evaluations": evaluations, "exact_zero": True}
        if left["delta_chi2"] * result["delta_chi2"] < 0:
            right = result
        else:
            left = result
    closest = min([left, right], key=lambda r: abs(r["delta_chi2"]))
    return {"kind": kind, "bracket": [left["lambda"], right["lambda"]],
            "closest_computed_lambda": closest["lambda"],
            "closest_delta_chi2": closest["delta_chi2"],
            "left": left, "right": right, "evaluations": evaluations,
            "exact_zero": False}


def environment() -> dict:
    return {"python": sys.version, "platform": platform.platform(),
            "numpy": np.__version__, "scipy": __import__("scipy").__version__,
            "workers": 3, "fingerprint": fingerprint(),
            "thread_env": {k: os.environ.get(k) for k in (
                "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}}


def main() -> None:
    for directory in (RESULTS, PROGRESS, EVIDENCE):
        directory.mkdir(parents=True, exist_ok=True)
    atomic_json(EVIDENCE / "environment.json", environment())
    all_rows = {"benchmark": [], "optimum": []}
    for kind in ("benchmark", "optimum"):
        for lam in GRID:
            starts = [[0.6870, 0.02236]] if kind == "benchmark" else [START_A, START_B, START_C]
            result = evaluate(kind, lam, starts)
            all_rows[kind].append(result)
        atomic_json(RESULTS / f"{kind}_grid.json",
                    {"rows": all_rows[kind], "fingerprint": fingerprint()})

    roots = []
    for kind in ("benchmark", "optimum"):
        for left, right in brackets(all_rows[kind]):
            roots.append(refine(kind, left, right))
    final = {"schema": SCHEMA, "status": "COMPLETE_LAMBDA_GRID",
             "complete": True, "scientific_pass": False,
             "joint_lcdm_total_chi2": LCDM,
             "grid": all_rows, "root_results": roots,
             "fingerprint": fingerprint(),
             "completed_utc": datetime.now(timezone.utc).isoformat()}
    atomic_json(RESULTS / "lambda_grid_comparison.json", final)
    print(json.dumps({"status": final["status"],
                      "grid": {k: [{"lambda": r["lambda"], "delta": r["delta_chi2"]}
                                 for r in v] for k, v in all_rows.items()},
                      "roots": [{k: r[k] for k in ("kind", "bracket", "closest_computed_lambda",
                                                   "closest_delta_chi2", "root_lambda", "exact_zero")
                                 if k in r} for r in roots],
                      "output": str(RESULTS / "lambda_grid_comparison.json")}, indent=2), flush=True)


if __name__ == "__main__":
    main()
