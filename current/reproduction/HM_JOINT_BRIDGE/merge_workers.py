#!/usr/bin/env python3
"""Merge independent worker results after all three workers completed."""
import argparse
import json
from pathlib import Path

from hm_joint_bridge import WORK, base_payload, write_result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("stage")
    parser.add_argument("--tags", nargs="+", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    runs = []
    signatures = []
    for tag in args.tags:
        path = WORK / "results" / f"{tag}.json"
        payload = json.loads(path.read_text())
        worker = payload["result"]
        if not worker["runs"]:
            raise SystemExit(f"no completed run in {path}")
        run = worker["runs"][0]
        if not run["success"]:
            raise SystemExit(f"worker {tag} did not converge: {run['message']}")
        runs.append(run)
        signatures.append(payload["source_sha256"] | payload["data_sha256"])
    if any(s != signatures[0] for s in signatures[1:]):
        raise SystemExit("worker source/data signatures differ")
    best = min(runs, key=lambda r: r["fun"])
    payload = base_payload(args.stage)
    payload.update({"best": best, "runs": runs,
                    "resume_notes": [r["resume_note"] for r in runs],
                    "worker_tags": args.tags,
                    "merge_rule": "minimum total chi2 among completed converged workers"})
    out = WORK / args.out
    write_result(out, payload)
    print(json.dumps({"stage": args.stage, "workers": len(runs),
                      "best_fun": best["fun"], "output": str(out)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
