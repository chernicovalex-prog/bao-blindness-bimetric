#!/usr/bin/env python3
"""Create the auditable H&M–A comparison without changing scientific inputs."""
import json
from pathlib import Path

WORK = Path(__file__).resolve().parent
R = WORK / "results"


def load(name):
    return json.loads((R / name).read_text())


lcdm = load("lcdm.json")["best"]
benchmark = load("benchmark.json")["best"]
optimum = load("optimum.json")["best"]
for name, run in (("lcdm", lcdm), ("benchmark", benchmark), ("optimum", optimum)):
    assert run["success"], name
assert benchmark["result"]["theta"] == 6.1
assert benchmark["result"]["OL"] == 0.699
assert benchmark["fixed_benchmark"] is True
assert optimum["fixed_benchmark"] is False

reference = lcdm["fun"]


def row(name, run):
    result = run["result"]
    parts = result["parts"]
    refparts = lcdm["result"]["parts"]
    return {
        "name": name,
        "total_chi2": run["fun"],
        "delta_chi2_vs_joint_lcdm": run["fun"] - reference,
        "parameters": {k: result.get(k) for k in
                       ("theta", "OL", "mFP_H0", "h", "wb", "Om")},
        "parts_chi2": parts,
        "delta_parts_vs_joint_lcdm": {k: parts[k] - refparts[k] for k in parts},
    }


rows = [row("LCDM_joint", lcdm), row("bimetric_benchmark_m25", benchmark),
        row("bimetric_optimum_m25", optimum)]
for mfp in (15, 45, 100):
    run = load(f"mfp_{mfp}.json")["result"]["best"]
    assert run["success"], f"mfp_{mfp}"
    rows.append(row(f"bimetric_optimum_m{mfp}", run))

payload = {
    "schema": "hm_joint_comparison_v1",
    "status": "FOCUSED_COMPARATOR_COMPLETE_NOT_HM_REPRODUCTION",
    "scientific_pass": False,
    "mcmc": False,
    "hm_published_pantheon_delta_chi2_map": -5.0,
    "hm_reference": "arXiv:2507.03743 Table 1; references/HM2025.html",
    "rows": rows,
    "optimum_improvement_over_benchmark": benchmark["fun"] - optimum["fun"],
    "remaining_gap_to_hm_at_m100": rows[-1]["delta_chi2_vs_joint_lcdm"] - (-5.0),
    "excluded_from_current_scope": [
        "MCMC and H&M chains", "full alpha/beta exploration", "Union3 and DES-Y5",
        "SH0ES local calibrators", "exact H&M r_d implementation and priors",
    ],
}
assert payload["optimum_improvement_over_benchmark"] > 0
assert all(r["delta_chi2_vs_joint_lcdm"] < 0 for r in rows[1:])

out = R / "comparison.json"
out.write_text(json.dumps(payload, indent=2) + "\n")
print(json.dumps(payload, indent=2))
