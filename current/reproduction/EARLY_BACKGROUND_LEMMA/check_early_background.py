#!/usr/bin/env python3
"""Numerical identity/bound checks for the early-background benchmark lemma."""
import hashlib
import json
import os
import pathlib
import platform
import sys
from datetime import datetime, timezone

import numpy as np
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
PROJECT = HERE.parents[3]
SRC = HERE.parent / "CANDIDATE_A/src"
sys.path.insert(0, str(SRC))
from core import Model


def sha256(path):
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


def main():
    m = Model()
    Om = m.solve_Om0()
    K = m.sin2 * m.mFP2
    B = m.B_params()

    mp.mp.dps = 80
    theta = mp.radians(mp.mpf(repr(m.theta_deg)))
    sin2 = mp.sin(theta) ** 2
    tan2 = mp.tan(theta) ** 2
    Kmp = sin2 * mp.mpf(repr(m.mFP_H0)) ** 2
    OL = mp.mpf(repr(m.Omega_L))
    alpha = mp.mpf(repr(m.alpha))
    beta = mp.mpf(repr(m.beta))
    Bmp = [OL * 3 - Kmp * (3 + 3 * alpha + beta),
           Kmp * (1 + 2 * alpha + beta),
           -Kmp * (alpha + beta), Kmp * beta,
           3 * tan2 * OL + Kmp * (-1 + alpha - beta)]
    B0_early = Bmp[0] / 3
    Om_mp = mp.mpf(repr(Om))
    Or_mp = mp.mpf(repr(m.Omega_r))
    rows = []
    for z in [3.0, 4.882, 5.0, 10.0, 11.72, 1090.0, 10000.0]:
        zmp = mp.mpf(repr(z))
        Omega_tot = Om_mp * (1 + zmp) ** 3 + Or_mp * (1 + zmp) ** 4
        c4 = tan2 * Bmp[3]
        c3 = 3 * tan2 * Bmp[2] - Bmp[4]
        c2 = 3 * (tan2 * Bmp[1] - Bmp[3])
        c1 = tan2 * (Bmp[0] + 3 * Omega_tot) - 3 * Bmp[2]

        def polynomial(y):
            return c4 * y ** 4 + c3 * y ** 3 + c2 * y ** 2 + c1 * y - Bmp[1]

        lo, hi = mp.mpf(0), mp.mpf(1)
        if polynomial(lo) >= 0 or polynomial(hi) <= 0:
            raise ValueError("finite-branch root is not bracketed")
        for _ in range(260):
            mid = (lo + hi) / 2
            value = polynomial(mid)
            if value == 0:
                lo = hi = mid
                break
            if value > 0:
                hi = mid
            else:
                lo = mid
        y = (lo + hi) / 2
        delta = 1 - y
        G = delta + delta ** 3
        ODE = OL - Kmp * G
        E2 = Omega_tot + ODE
        E2_early = Omega_tot + B0_early
        residual = E2 - E2_early
        identity_residual = Kmp * (2 - G)
        relative = residual / E2_early if E2_early > 0 else None
        upper = 2 * Kmp / E2_early if E2_early > 0 else None
        rows.append({
            "z": z, "y": float(y), "delta": float(delta), "G": float(G),
            "Omega_DE": float(ODE), "Omega_tot": float(Omega_tot),
            "E2": float(E2), "E2_early": float(E2_early),
            "residual_direct": float(residual),
            "residual_identity": float(identity_residual),
            "identity_error": float(residual - identity_residual),
            "relative_residual": float(relative) if relative is not None else None,
            "relative_upper_bound": float(upper) if upper is not None else None,
            "early_positive": bool(E2_early > 0),
            "absolute_residual_bound": bool(0 < residual < 2 * Kmp),
            "relative_bound_holds": bool(relative is None or relative < upper),
            "evaluator": "mpmath_bisect_dps80",
        })

    checks = {
        "B0_relation": abs(B0_early - (m.Omega_L - 2 * K)) < 1e-12,
        "B1_positive": B[1] > 0,
        "all_finite": all(np.all(np.isfinite([v for v in r.values()
                                              if isinstance(v, (int, float)) and not isinstance(v, bool)]))
                          for r in rows),
        "identity_all_rows": all(abs(r["identity_error"]) < 1e-30 for r in rows),
        "absolute_bound_all_rows": all(r["absolute_residual_bound"] for r in rows),
        "relative_bound_where_defined": all(r["relative_bound_holds"] for r in rows),
        "early_positive_all_sampled": all(r["early_positive"] for r in rows),
        "y_decreases_high_z": rows[-1]["y"] < rows[-2]["y"] < rows[-3]["y"],
        "relative_residual_decreases_high_z": rows[-1]["relative_residual"] < rows[-2]["relative_residual"] < rows[-3]["relative_residual"],
    }
    checks = {key: bool(value) for key, value in checks.items()}
    payload = {
        "schema": "EARLY_BACKGROUND_LEMMA_CHECK_V1",
        "status": "COMPLETE_NUMERIC_IDENTITY_CHECK",
        "scientific_pass": False,
        "benchmark": {"theta_deg": m.theta_deg, "mFP_H0": m.mFP_H0,
                      "alpha": m.alpha, "beta": m.beta, "Omega_L": m.Omega_L,
                      "Omega_r": m.Omega_r, "Omega_m_closure": Om},
        "K": K, "two_K": 2 * K, "B0": B[0], "B0_over_3": float(B0_early),
        "B1": B[1], "rows": rows, "checks": checks,
        "all_checks_true": all(checks.values()),
        "source_sha256": {
            "core.py": sha256(SRC / "core.py"),
            "proof": sha256(HERE / "EARLY_BACKGROUND_LEMMA.md"),
            "driver": sha256(pathlib.Path(__file__).resolve()),
        },
        "environment": {"python": sys.version, "platform": platform.platform(),
                        "numpy": np.__version__, "mpmath": mp.__version__,
                        "mpmath_dps": mp.mp.dps},
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Numeric checks of exact algebra, not scientific PASS and not nonlinear screening proof.",
    }
    atomic_json(HERE / "results/early_background_check.json", payload)
    print(json.dumps({"status": payload["status"], "all_checks_true": payload["all_checks_true"],
                      "B0_over_3": float(B0_early), "two_K": 2 * K,
                      "rows": [{"z": r["z"], "relative_residual": r["relative_residual"],
                                "upper_bound": r["relative_upper_bound"]} for r in rows]}, indent=2))
    return 0 if payload["all_checks_true"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
