#!/usr/bin/env python3
"""Read-only assembly of existing lambda-grid checkpoints; no optimization."""
import hashlib
import json
import os
import pathlib
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
import sys
sys.path.insert(0, str(HERE.parent / "HM_JOINT_BRIDGE"))
import hm_joint_bridge as H

RESULTS = HERE / "results"
PROGRESS = HERE / "progress"
FP_SOURCE = H.source_signature()
FP_DATA = H.data_signature()
SCHEMA = "HM_LAMBDA_GRID_V1"
LCDM = 1226.716102033954
GRID = [0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]
MID_BENCHMARK = [0.65625, 0.6640625, 0.671875, 0.6875]
MID_OPTIMUM = [0.65625, 0.6640625, 0.671875, 0.6875, 0.65625]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def load(task):
    payload = json.loads((PROGRESS / f"{task}.json").read_text())
    fp = payload["fingerprint"]
    assert fp["schema"] == SCHEMA
    assert fp["source_sha256"] == FP_SOURCE
    assert fp["data_sha256"] == FP_DATA
    return payload


def best_success(records):
    good = [p["record"] for p in records if p.get("complete") and p.get("record", {}).get("success")]
    if not good:
        raise RuntimeError("no successful record in point")
    return min(good, key=lambda r: r["fun"])


def point(kind, lam, n_starts):
    print(f"ASSEMBLE_POINT {kind} {lam}", flush=True)
    records = [load(f"{kind}_l{lam:.6f}_s{i}") for i in range(n_starts)]
    best = best_success(records)
    result = best["result"]
    row = {"kind": kind, "lambda": lam, "total_chi2": result["total"],
           "delta_chi2": result["total"] - LCDM, "best": best,
           "n_success": len([p for p in records if p.get("complete") and p.get("record", {}).get("success")]),
           "n_runs": len(records)}
    atomic_json(RESULTS / f"{kind}_l{lam:.6f}.json",
                {"row": row, "source": "read-only assembly of existing progress"})
    return row


def root_result(kind, rows):
    rows = sorted(rows, key=lambda r: r["lambda"])
    for left, right in zip(rows, rows[1:]):
        if left["delta_chi2"] * right["delta_chi2"] < 0:
            closest = min([left, right], key=lambda r: abs(r["delta_chi2"]))
            return {"kind": kind, "bracket": [left["lambda"], right["lambda"]],
                    "closest_computed_lambda": closest["lambda"],
                    "closest_delta_chi2": closest["delta_chi2"],
                    "left": left, "right": right, "exact_zero": False}
    return None


def main():
    all_rows = {"benchmark": [], "optimum": []}
    for kind in ("benchmark", "optimum"):
        for lam in GRID:
            all_rows[kind].append(point(kind, lam, 1 if kind == "benchmark" else 3))
        atomic_json(RESULTS / f"{kind}_grid.json",
                    {"rows": all_rows[kind], "source": "read-only assembly"})
    mids = [point("benchmark", lam, 1) for lam in MID_BENCHMARK]
    opts = [point("optimum", lam, 4) for lam in MID_OPTIMUM[:4]]
    roots = [root_result("benchmark", all_rows["benchmark"] + mids),
             root_result("optimum", all_rows["optimum"] + opts)]
    incomplete = []
    for path in sorted(PROGRESS.glob("*.json")):
        payload = json.loads(path.read_text())
        if not payload.get("complete"):
            incomplete.append({"task": path.stem, "evaluations": payload.get("evaluations"),
                               "best_fun": payload.get("best_fun"), "status": "RUN_INCOMPLETE"})
    final = {"schema": SCHEMA, "status": "COMPLETE_LAMBDA_GRID",
             "complete": True, "scientific_pass": False,
             "joint_lcdm_total_chi2": LCDM,
             "grid": all_rows, "root_results": roots,
             "incomplete_starts_excluded": incomplete,
             "assembly": "read-only; no optimizer was run by this assembler",
             "fingerprint": {"source_sha256": H.source_signature(),
                             "data_sha256": H.data_signature(),
                             "assembler_sha256": sha(pathlib.Path(__file__).resolve()),
                             "protocol_sha256": sha(HERE / "PROTOCOL.md")},
             "completed_utc": datetime.now(timezone.utc).isoformat()}
    atomic_json(RESULTS / "lambda_grid_comparison.json", final)
    print(json.dumps({"status": final["status"], "roots": roots,
                      "incomplete_starts_excluded": incomplete}, indent=2))


if __name__ == "__main__":
    main()
