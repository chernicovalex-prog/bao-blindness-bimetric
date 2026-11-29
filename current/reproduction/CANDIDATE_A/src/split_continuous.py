#!/usr/bin/env python3
"""Checkpointed optimizer coordinates and per-probe splits at continuous minima."""
import argparse
import hashlib
import json
import os
import pathlib
import sys
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import anchor_scan as a

RESULTS = HERE.parent / "results"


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


def fingerprint():
    return {
        "src/split_continuous.py": sha(pathlib.Path(__file__).resolve()),
        "src/anchor_scan.py": sha(HERE / "anchor_scan.py"),
        "src/core.py": sha(HERE / "core.py"),
        "src/probes/cmb.py": sha(HERE / "probes/cmb.py"),
        "src/probes/bao.py": sha(HERE / "probes/bao.py"),
        "src/probes/sne.py": sha(HERE / "probes/sne.py"),
        "results/anchor_scan.json": sha(RESULTS / "anchor_scan.json"),
    }


def compute(theta):
    output = RESULTS / f"split_theta_{theta:.1f}.json"
    if output.exists():
        old = json.loads(output.read_text())
        if old.get("complete") and old.get("source_sha256") == fingerprint():
            print(f"RESUME_SKIP theta={theta}", flush=True)
            return old
    a.bao.load_desi()
    a.sne.load_pantheon()
    refs = json.loads((RESULTS / "anchor_scan.json").read_text())["refs"]
    print(f"START theta={theta}", flush=True)
    theta_value, ol, _ = a.theta_profile(thetas=(theta,), refs=refs)[0]
    absolute = a.probe_row(theta_value, ol)
    deltas = {key: absolute[i + 1] - refs[key] for i, key in enumerate(("bao", "sne", "cmb"))}
    payload = {
        "schema": "SPLIT_CONTINUOUS_V1", "complete": True,
        "scientific_pass": False,
        "command": f"python3 split_continuous.py --theta {theta}",
        "references_chi2": refs,
        "theta_deg": theta_value, "Omega_L": ol,
        "absolute_chi2": {"BAO": absolute[1], "SNe": absolute[2], "CMB": absolute[3], "joint": absolute[4]},
        "delta_chi2": deltas, "delta_joint": sum(deltas.values()),
        "rounded_article_values": {
            "theta_deg": round(theta_value, 1), "Omega_L": round(ol, 4),
            "BAO": round(deltas["bao"], 2), "SNe": round(deltas["sne"], 2),
            "CMB": round(deltas["cmb"], 2), "joint": round(sum(deltas.values()), 2),
        },
        "source_sha256": fingerprint(),
        "completed_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(output, payload)
    print(f"CHECKPOINT_COMPLETE theta={theta_value} OL={ol} joint={payload['delta_joint']}", flush=True)
    return payload


def merge():
    rows = [json.loads((RESULTS / f"split_theta_{theta:.1f}.json").read_text()) for theta in (12.2, 30.0)]
    for row in rows:
        if not row.get("complete") or row.get("source_sha256") != fingerprint():
            raise RuntimeError("stale or incomplete split checkpoint")
    payload = {"schema": "SPLIT_CONTINUOUS_V1", "status": "COMPLETE_SPLIT_CONTINUOUS",
               "scientific_pass": False, "command": "python3 split_continuous.py --merge",
               "references_chi2": rows[0]["references_chi2"], "rows": rows,
               "source_sha256": fingerprint(), "completed_utc": datetime.now(timezone.utc).isoformat()}
    atomic_json(RESULTS / "split_continuous.json", payload)
    print(json.dumps({"status": payload["status"], "rows": len(rows)}, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--theta", type=float)
    parser.add_argument("--merge", action="store_true")
    args = parser.parse_args()
    if args.merge:
        merge()
    elif args.theta is not None:
        compute(args.theta)
    else:
        for theta in (12.2, 30.0):
            compute(theta)
        merge()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
