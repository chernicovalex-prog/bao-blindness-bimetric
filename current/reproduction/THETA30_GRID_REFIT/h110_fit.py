#!/usr/bin/env python3
"""Frozen H110 nested CMB fit; only the upper h bound differs from H94."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

RUN_DIR = Path(__file__).resolve().parent
ROOT = RUN_DIR.parent
sys.path.insert(0, str(ROOT / "CANDIDATE_A/src"))
from core import Model
from probes import cmb

H_UPPER = 1.10


def evaluate(OL):
    model = Model(theta_deg=30.0, Omega_L=OL)

    def objective(p):
        h, wb = p
        if not (0.55 < h < H_UPPER and 0.015 < wb < 0.025):
            return 1e10
        return cmb.chi2(cmb.vec_bimetric_m(model, h, wb)[0])

    best, x0 = 1e10, None
    for h in np.linspace(0.60, 0.85, 18):
        for wb in np.linspace(0.016, 0.024, 13):
            value = objective([h, wb])
            if value < best:
                best, x0 = value, [h, wb]
    res = minimize(objective, x0, method="Nelder-Mead",
                   options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 4000})
    h, wb = map(float, res.x)
    vec, Om = cmb.vec_bimetric_m(model, h, wb)
    value = float(cmb.chi2(vec))
    cmb._Y_CACHE.clear()
    assert res.success, res
    assert h < H_UPPER - 1e-6, (OL, h, res)
    return {"Omega_L": float(OL), "CMB": value, "h": h, "wb": wb,
            "Om": float(Om), "success": bool(res.success),
            "status": int(res.status), "message": str(res.message),
            "nit": int(res.nit), "nfev": int(res.nfev),
            "h_upper": H_UPPER, "new_boundary_contact": False}
