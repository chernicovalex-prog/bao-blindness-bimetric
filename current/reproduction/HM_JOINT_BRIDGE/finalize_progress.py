#!/usr/bin/env python3
"""Finalize a completed checkpoint without repeating its scientific computation."""
import argparse
import json

from hm_joint_bridge import WORK, base_payload, write_result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("tag")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    progress_path = WORK / "work" / f"{args.tag}.progress.json"
    progress = json.loads(progress_path.read_text())
    if not progress.get("complete"):
        raise SystemExit("progress is incomplete; refusing finalization")
    record = progress.get("final_record")
    if not record or not record.get("success"):
        raise SystemExit("final optimizer record is absent or not converged")
    payload = base_payload("worker")
    payload.update({"worker_tag": args.tag, "model": progress["model"],
                    "mfp": progress["mfp"],
                    "result": {"best": record, "runs": [record],
                               "resume_notes": [record["resume_note"]]},
                    "finalized_from_progress": str(progress_path),
                    "finalization_recomputed_science": False})
    # Preserve the exact checkpoint signature in the finalized payload.
    payload["source_sha256"] = progress["signature"]["source_sha256"]
    payload["data_sha256"] = progress["signature"]["data_sha256"]
    out = WORK / args.out
    write_result(out, payload)
    print(json.dumps({"tag": args.tag, "fun": record["fun"],
                      "success": record["success"], "output": str(out)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
