#!/usr/bin/env python3
"""BRANCH_CONVENTION_CHECK_R1: unique-root proof across article conventions."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

RUN_DIR = Path(__file__).resolve().parent
ROOT = RUN_DIR.parent
SRC = ROOT / "CANDIDATE_A/src"
sys.path.insert(0, str(SRC))
from core import Model, OMEGA_R_NU, OMEGA_R_PHOTONS
from probes import cmb

RUN_ID = "BRANCH_CONVENTION_CHECK_R1"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8") as stream:
        json.dump(payload, stream, ensure_ascii=False, indent=2, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.chmod(temporary, 0o644)
    os.replace(temporary, path)


def fingerprints():
    return {"protocol_sha256": sha(RUN_DIR / "PROTOCOL.md"),
            "script_sha256": sha(Path(__file__)),
            "inputs_sha256": sha(RUN_DIR / "INPUT_FINGERPRINTS.tsv"),
            "environment_sha256": sha(RUN_DIR / "ENVIRONMENT.json")}


def case_result(name, model, om, h=None):
    is_cmb = h is not None

    def density(z):
        return float(cmb.omega_ng(z, om, h)) if is_cmb else float(om * (1 + z) ** 3 + model.Omega_r * (1 + z) ** 4)

    def production_root(z):
        return float(cmb.solve_y_cmb(model, z, om, h)) if is_cmb else float(model.solve_y(z, om))

    def enthalpy(z):
        zp = 1 + z
        if is_cmb:
            base = 3 * om * zp ** 3
            if zp <= cmb.Z_NR:
                return float(base + 4 * cmb.OMEGA_GAMMA_H2 / h ** 2 * zp ** 4
                             + 3 * cmb.OMEGA_NU / h ** 2 * zp ** 3)
            return float(base + 4 * cmb.OMEGA_R_H2 / h ** 2 * zp ** 4)
        return float(3 * om * zp ** 3 + 4 * model.Omega_r * zp ** 4)

    density0 = density(0)
    c4, c3, c2, c1, c0 = model.quartic_coeffs(density0)
    critical = np.roots([12 * c4, 6 * c3, 2 * c2])
    candidates = [0.0] + [float(x.real) for x in critical
                          if abs(x.imag) < 1e-9 and x.real >= 0]

    def py(y, dens):
        a4, a3, a2, a1, _ = model.quartic_coeffs(dens)
        return float(4 * a4 * y ** 3 + 3 * a3 * y ** 2 + 2 * a2 * y + a1)

    py_candidates = [{"y": y, "P_y": py(y, density0)} for y in candidates]
    minimum = min(py_candidates, key=lambda row: row["P_y"])
    p0 = -model.B_params()[1]
    p1 = 3 * model.tan2 * density0
    assert minimum["P_y"] > 0, (name, minimum)
    assert p0 < 0 and p1 > 0, (name, p0, p1)

    join_z = cmb.Z_NR - 1
    special = {0.0, 2.33, 5.0, 10.0, 12.0, 1090.0}
    if is_cmb:
        special.update({join_z - 1e-6, join_z, join_z + 1e-6})
    special = sorted(special)
    rows = []
    for z in special:
        dens = density(z)
        coeffs = model.quartic_coeffs(dens)
        roots = np.roots(coeffs)
        positive = sorted(float(x.real) for x in roots
                          if abs(x.imag) <= 1e-6 * max(1.0, abs(x)) and x.real > 0)
        solver = production_root(z)
        assert len(positive) == 1, (name, z, roots)
        difference = abs(positive[0] - solver)
        tolerance = 5e-10 if z == 1090 else 2e-10
        assert difference < tolerance, (name, z, positive[0], solver, difference)
        y = solver
        derivative = 3 * model.tan2 * y * enthalpy(z) / py(y, dens)
        assert derivative > 0, (name, z, derivative)
        polynomial_p1 = float(np.sum(coeffs))
        assert abs(polynomial_p1 - 3 * model.tan2 * dens) < 1e-7 * max(1, abs(dens))
        rows.append({"z": z, "root_enumeration": positive[0], "production_root": solver,
                     "abs_difference": difference, "P_y_at_root": py(y, dens),
                     "dy_dln_a": float(derivative)})

    grid = np.unique(np.concatenate([np.linspace(0, 1090, 200), np.array(special)]))
    densities = np.array([density(float(z)) for z in grid])
    density_drop = float(np.max(-np.diff(densities))) if len(grid) > 1 else 0.0
    scale = max(1.0, float(np.max(densities)))
    assert density_drop <= 1e-10 * scale, (name, density_drop, scale)
    derivative_min = min(3 * model.tan2 * production_root(float(z)) * enthalpy(float(z))
                         / py(production_root(float(z)), density(float(z))) for z in grid)
    assert derivative_min > 0
    join = None
    if is_cmb:
        # One-sided analytic limits at the same join point. Neighboring
        # finite-z samples include the intended derivative jump and are not
        # a continuity test.
        zp = cmb.Z_NR
        left = float(om * zp ** 3 + cmb.OMEGA_GAMMA_H2 / h ** 2 * zp ** 4
                     + cmb.OMEGA_NU / h ** 2 * zp ** 3)
        right = float(om * zp ** 3 + cmb.OMEGA_R_H2 / h ** 2 * zp ** 4)
        center = density(join_z)
        join = {"z": join_z, "left_limit": left, "center": center, "right_limit": right,
                "max_abs_continuity_difference": max(abs(left - center), abs(right - center))}
        assert join["max_abs_continuity_difference"] < 1e-8
    return {"name": name, "h": h, "Omega_m": float(om), "density_at_z0": density0,
            "P_y_candidates_at_z0": py_candidates, "global_P_y_bound": minimum,
            "P_at_y0": float(p0), "P_at_y1_z0": float(p1),
            "root_checks": rows, "max_root_difference": max(r["abs_difference"] for r in rows),
            "density_max_drop_on_grid": density_drop, "min_dy_dln_a_on_grid": float(derivative_min),
            "neutrino_join": join, "all_checks_passed": True}


def valid_complete():
    result = RUN_DIR / "results/branch_convention_check.json"
    checkpoint_path = RUN_DIR / "checkpoints/complete.json"
    if not result.is_file() or not checkpoint_path.is_file():
        return False
    checkpoint = json.loads(checkpoint_path.read_text())
    return (checkpoint.get("status") == "COMPLETE" and checkpoint.get("success") is True
            and all(checkpoint.get(k) == v for k, v in fingerprints().items())
            and checkpoint.get("output_sha256") == sha(result))


def main():
    started = time.time()
    result_path = RUN_DIR / "results/branch_convention_check.json"
    if valid_complete():
        print(f"{RUN_ID}: COMPLETE checkpoint verified; no recomputation")
        return 0
    try:
        cases = []
        for name, radiation in (("BAO_photons", OMEGA_R_PHOTONS), ("SNe_scalar", OMEGA_R_NU)):
            model = Model(Omega_r=radiation)
            cases.append(case_result(name, model, model.solve_Om0()))
        cmb_model = Model(Omega_r=OMEGA_R_NU)
        for h in (0.55, 0.6868767439372414, 0.88):
            om = cmb.solve_Om0_nu(cmb_model, h)
            cases.append(case_result(f"CMB_h_{h:.12f}", cmb_model, om, h))
        assert all(case["all_checks_passed"] for case in cases)
        payload = {"run_id": RUN_ID, "status": "COMPLETE", "success": True,
                   "elapsed_seconds": time.time() - started, "fingerprints": fingerprints(),
                   "cases": cases, "scientific_pass": False, "article_modified": False}
        atomic_json(result_path, payload)
        checkpoint = {"run_id": RUN_ID, "status": "COMPLETE", "success": True,
                      "elapsed_seconds": payload["elapsed_seconds"], **fingerprints(),
                      "output": str(result_path.relative_to(RUN_DIR)), "output_sha256": sha(result_path)}
        atomic_json(RUN_DIR / "checkpoints/complete.json", checkpoint)
        for case in cases:
            print(case["name"], "Om=", case["Omega_m"], "minP_y=", case["global_P_y_bound"],
                  "max_root_diff=", case["max_root_difference"], "min_dy/dln_a=", case["min_dy_dln_a_on_grid"])
        print("ALL BRANCH CONVENTION CHECKS PASSED")
        return 0
    except Exception as exc:
        checkpoint = {"run_id": RUN_ID, "status": "FAILED", "success": False,
                      "error": f"{type(exc).__name__}: {exc}", **fingerprints()}
        atomic_json(RUN_DIR / "checkpoints/complete.json", checkpoint)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
