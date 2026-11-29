#!/usr/bin/env python3
"""Replace only theta=30 CMB grid values using the frozen extended-h fit."""
import concurrent.futures
import copy
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import sys
import time

RUN_DIR = Path(__file__).resolve().parent
ROOT = RUN_DIR.parent
sys.path.insert(0, str(ROOT / "CANDIDATE_A/src"))
sys.path.insert(0, str(ROOT / "THETA30_HBOUNDARY_CHECK"))
import h110_fit as hc

RUN_ID = "THETA30_GRID_REFIT_H110_R1"
BASE = ROOT / "CANDIDATE_A/results/anchor_scan.json"
ACCEPTED = ROOT / "THETA30_HBOUNDARY_CHECK/results/extended_profile.json"
OUT = ROOT / "CANDIDATE_A/results/anchor_scan_editorial.json"
RESULT = RUN_DIR / "results_h110/theta30_grid_refit.json"
BASE_OL = [0.60, 0.64, 0.68, 0.699, 0.72, 0.76, 0.78]
EXT_OL = [0.80, 0.82, 0.86, 0.90]
WORKERS = min(2, len(os.sched_getaffinity(0)))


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


def environment():
    return {name: importlib.metadata.version(name)
            for name in ["numpy", "scipy", "pandas", "matplotlib", "sympy"]}


def fingerprints():
    return {
        "protocol_sha256": sha(RUN_DIR / "PROTOCOL_H110.md"),
        "script_sha256": sha(Path(__file__)),
        "h110_script_sha256": sha(RUN_DIR / "h110_fit.py"),
        "base_anchor_sha256": sha(BASE),
        "accepted_profile_sha256": sha(ACCEPTED),
        "environment_sha256": sha(RUN_DIR / "ENVIRONMENT.json"),
    }


def unit_path(ol):
    return RUN_DIR / "results_h110/units" / f"OL_{ol:.3f}.json"


def compute_cmb(ol):
    return hc.evaluate(float(ol))


def valid_unit(ol, fp):
    path = unit_path(ol)
    if not path.is_file():
        return False
    data = json.loads(path.read_text())
    return (data.get("status") == "COMPLETE" and data.get("success") is True
            and data.get("fingerprints") == fp
            and data.get("cmb", {}).get("success") is True
            and data.get("cmb", {}).get("new_boundary_contact") is False)


def base_rows(base):
    rows = {}
    for section in ["grid_2D", "grid_2D_ext"]:
        for row in base[section]:
            if row[0] == 30.0:
                rows[float(row[1])] = (section, row)
    assert set(rows) == set(BASE_OL + EXT_OL), sorted(rows)
    return rows


def non30_numeric_equal(a, b, path=""):
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a) == set(b), path
        for key in a:
            non30_numeric_equal(a[key], b[key], f"{path}.{key}")
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)):
            non30_numeric_equal(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        assert a == b, (path, a, b)
    else:
        assert a == b, (path, a, b)


def compare_non30(base, consolidated):
    for key in base:
        if key not in ["grid_2D", "grid_2D_ext", "theta_profile_continuous"]:
            non30_numeric_equal(base[key], consolidated[key], key)
    for section in ["grid_2D", "grid_2D_ext"]:
        a = [r for r in base[section] if r[0] != 30.0]
        b = [r for r in consolidated[section] if r[0] != 30.0]
        non30_numeric_equal(a, b, section + ".non30")
    a = [r for r in base["theta_profile_continuous"]["rows"] if r[0] != 30.0]
    b = [r for r in consolidated["theta_profile_continuous"]["rows"] if r[0] != 30.0]
    non30_numeric_equal(a, b, "theta_profile.non30")


def main():
    started = time.time()
    fp = fingerprints()
    if RESULT.is_file() and OUT.is_file():
        result = json.loads(RESULT.read_text())
        if (result.get("status") == "COMPLETE" and result.get("success") is True
                and result.get("fingerprints") == fp
                and result.get("output_sha256") == sha(OUT)):
            print(RUN_ID + ": verified complete; no recomputation")
            return 0
    base = json.loads(BASE.read_text())
    accepted = json.loads(ACCEPTED.read_text())["best"]
    rows = base_rows(base)
    completed = {}
    pending = []
    for ol in BASE_OL + EXT_OL:
        if valid_unit(ol, fp):
            completed[ol] = json.loads(unit_path(ol).read_text())
            print(f"RESUME complete OL={ol:.3f}", flush=True)
        else:
            pending.append(ol)
    if pending:
        with concurrent.futures.ProcessPoolExecutor(max_workers=WORKERS) as pool:
            futures = {pool.submit(compute_cmb, ol): ol for ol in pending}
            for future in concurrent.futures.as_completed(futures):
                ol = futures[future]
                cmb = future.result()
                assert cmb["success"] and not cmb["new_boundary_contact"], cmb
                section, old = rows[ol]
                unit = {
                    "run_id": RUN_ID, "status": "COMPLETE", "success": True,
                    "theta": 30.0, "Omega_L": ol, "base_section": section,
                    "base_bao_delta": old[2], "base_sne_delta": old[3],
                    "previous_cmb_delta": old[4], "previous_joint_delta": old[5],
                    "cmb": cmb, "new_cmb_delta": cmb["CMB"],
                    "new_joint_delta": old[2] + old[3] + cmb["CMB"],
                    "fingerprints": fp, "elapsed_seconds": time.time() - started,
                }
                atomic_json(unit_path(ol), unit)
                completed[ol] = unit
                print(f"COMPLETE OL={ol:.3f} CMB={cmb['CMB']:.12g} joint={unit['new_joint_delta']:.12g}", flush=True)
    minimum_check = hc.evaluate(accepted["Omega_L"])
    assert minimum_check["success"] and not minimum_check["new_boundary_contact"]
    assert abs(minimum_check["CMB"] - accepted["absolute_chi2"]["CMB"]) < 1e-7, minimum_check
    print("H110_MINIMUM_CHECK", minimum_check, flush=True)
    consolidated = copy.deepcopy(base)
    for ol, unit in completed.items():
        section, old = rows[ol]
        new = [30.0, ol, old[2], old[3], unit["new_cmb_delta"], unit["new_joint_delta"]]
        consolidated[section] = [new if r[0] == 30.0 and r[1] == ol else r
                                  for r in consolidated[section]]
    profile_row = [30.0, accepted["Omega_L"], accepted["joint_delta"]]
    consolidated["theta_profile_continuous"]["rows"] = [
        profile_row if r[0] == 30.0 else r
        for r in consolidated["theta_profile_continuous"]["rows"]]
    consolidated["editorial_provenance"] = {
        "run_id": RUN_ID,
        "base_anchor_sha256": sha(BASE),
        "theta30_grid_result": "reproduction/THETA30_GRID_REFIT/results_h110/theta30_grid_refit.json",
        "theta30_minimum": "reproduction/THETA30_HBOUNDARY_CHECK/results/extended_profile.json",
        "rule": "only theta=30 CMB and dependent joint/profile values changed; all grid CMB fits use H110",
        "scientific_pass": False,
    }
    compare_non30(base, consolidated)
    assert len(completed) == 11
    assert profile_row[1] == 0.8398691309800983
    assert profile_row[2] == 944.5047931553647
    for section in ["grid_2D", "grid_2D_ext"]:
        for row in consolidated[section]:
            if row[0] == 30.0:
                assert abs(row[5] - (row[2] + row[3] + row[4])) < 1e-12
    atomic_json(OUT, consolidated)
    result = {
        "run_id": RUN_ID, "status": "COMPLETE", "success": True,
        "units_complete": len(completed), "units_total": 11,
        "workers": WORKERS, "elapsed_seconds": time.time() - started,
        "fingerprints": fp, "output": str(OUT.relative_to(ROOT)),
        "output_sha256": sha(OUT), "scientific_pass": False,
        "article_modified": False,
        "theta30_profile": profile_row,
        "minimum_h110_check": minimum_check,
        "non30_numeric_match": True,
    }
    atomic_json(RESULT, result)
    print(json.dumps({"status": "COMPLETE", "units": 11,
                      "theta30_profile": profile_row,
                      "output_sha256": sha(OUT)}, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
