#!/usr/bin/env python3
"""Regenerate quoted Pantheon+ redshift-convention variants with provenance."""
import hashlib
import json
import os
import pathlib
import sys
from datetime import datetime, timezone

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import interp1d
from scipy.optimize import minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from core import Model, OMEGA_R_NU
from probes import sne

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


def lcdm_mu(Om, mask, zcol):
    E2g = Om * (1 + sne.Z_FINE) ** 3 + OMEGA_R_NU * (1 + sne.Z_FINE) ** 4 + (1 - Om - OMEGA_R_NU)
    ic = cumulative_trapezoid(1.0 / np.sqrt(E2g), sne.Z_FINE, initial=0.0)
    zc = sne.DF[zcol][mask]
    zh = sne.DF["zHEL"][mask]
    DL = (1.0 + zh) * sne.C_H0 * np.interp(zc, sne.Z_FINE, ic)
    return 5.0 * np.log10(DL) + 25.0


def bimetric_mu(mask, zcol):
    m = Model(Omega_r=OMEGA_R_NU)
    Om = m.solve_Om0()
    E2g = np.array([m.E2_bim(z, Om) for z in sne.Z_FINE])
    ic = cumulative_trapezoid(1.0 / np.sqrt(E2g), sne.Z_FINE, initial=0.0)
    dmi = interp1d(sne.Z_FINE, ic, kind="cubic", fill_value="extrapolate")
    zc = sne.DF[zcol][mask]
    zh = sne.DF["zHEL"][mask]
    DL = (1.0 + zh) * sne.C_H0 * dmi(zc)
    return 5.0 * np.log10(DL) + 25.0, Om


def evaluate(name, selection, integral):
    mask = sne.DF[selection[0]] > selection[1]
    cov = sne.DF["COV_FULL"][np.ix_(mask, mask)]
    cinv = np.linalg.inv(cov)

    def chi2(mu):
        r = sne.DF["m_b_corr"][mask] - mu
        cr = cinv @ r
        return float(r @ cr - np.sum(cr) ** 2 / np.sum(cinv))

    mu_b, Om_b = bimetric_mu(mask, integral)
    ref = minimize_scalar(lambda om: chi2(lcdm_mu(om, mask, integral)),
                          bounds=(0.2, 0.5), method="bounded", options={"xatol": 1e-12})
    return {"name": name, "selection_column": selection[0], "selection_cut": selection[1],
            "integral_column": integral, "N": int(mask.sum()), "Omega_m_bimetric": Om_b,
            "chi2_bimetric": chi2(mu_b), "Omega_m_lcdm": float(ref.x),
            "chi2_lcdm_min": float(ref.fun),
            "delta_chi2": chi2(mu_b) - float(ref.fun)}


def main():
    sne.load_pantheon()
    rows = [
        evaluate("zCMB_selection_zCMB_integral", ("zCMB", 0.01), "zCMB"),
        evaluate("zHD_selection_zCMB_integral", ("zHD", 0.01), "zCMB"),
        evaluate("zCMB_selection_zHD_integral", ("zCMB", 0.01), "zHD"),
        evaluate("zCMB_selection_zHD_integral_HM_cut", ("zCMB", 0.023), "zHD"),
    ]
    by_name = {r["name"]: r for r in rows}
    checks = {
        "zCMB_full_delta_6.50": abs(by_name["zCMB_selection_zCMB_integral"]["delta_chi2"] - 6.50) < 0.02,
        "zCMB_full_Om_0.347": abs(by_name["zCMB_selection_zCMB_integral"]["Omega_m_lcdm"] - 0.347) < 0.001,
        "integral_only_delta_6.33": abs(by_name["zHD_selection_zCMB_integral"]["delta_chi2"] - 6.33) < 0.02,
        "integral_only_Om_0.346": abs(by_name["zHD_selection_zCMB_integral"]["Omega_m_lcdm"] - 0.346) < 0.001,
        "selection_only_delta_3.10": abs(by_name["zCMB_selection_zHD_integral"]["delta_chi2"] - 3.10) < 0.02,
        "HM_zCMB_0.023_delta_2.69": abs(by_name["zCMB_selection_zHD_integral_HM_cut"]["delta_chi2"] - 2.69) < 0.02,
    }
    payload = {
        "schema": "SNE_VARIANTS_V1", "status": "COMPLETE_SNE_VARIANTS",
        "scientific_pass": False,
        "command": "python3 sne_variants.py",
        "rows": rows, "checks": checks, "all_checks_true": all(checks.values()),
        "source_sha256": {
            "src/sne_variants.py": sha(pathlib.Path(__file__).resolve()),
            "src/probes/sne.py": sha(HERE / "probes/sne.py"),
            "src/core.py": sha(HERE / "core.py"),
            "data/Pantheon+SH0ES.dat": sha(HERE.parent / "data/Pantheon+SH0ES.dat"),
            "data/Pantheon+SH0ES_STAT+SYS.cov": sha(HERE.parent / "data/Pantheon+SH0ES_STAT+SYS.cov"),
        },
        "completed_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(RESULTS / "sne_variants.json", payload)
    print(json.dumps(payload, indent=2))
    return 0 if payload["all_checks_true"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
