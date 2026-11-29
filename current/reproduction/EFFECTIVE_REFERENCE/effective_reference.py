#!/usr/bin/env python3
"""EFFECTIVE_REFERENCE_R1: frozen paired effective-reference decomposition."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import interp1d
from scipy.optimize import brentq, minimize_scalar

RUN_DIR = Path(__file__).resolve().parent
ROOT = RUN_DIR.parent
# Original laboratory location: 06_Progoni/EFFECTIVE_REFERENCE.
# Package location: ARTICLE_A_V3/reproduction/EFFECTIVE_REFERENCE.
if (ROOT / "CANDIDATE_A/src").is_dir():
    SRC = ROOT / "CANDIDATE_A/src"
else:
    SRC = ROOT / "ARTICLE_A_V3/reproduction/CANDIDATE_A/src"
sys.path.insert(0, str(SRC))
from core import Model, E2_lcdm, OMEGA_R_NU, OMEGA_R_PHOTONS
from probes import bao, sne

RUN_ID = "EFFECTIVE_REFERENCE_R1"
EXPECTED = {"bao": 0.1792316, "sne_full": 2.9357483, "sne_diag": 7.3152047}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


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


def ref_grids(model, om, zgrid):
    matter = om * (1 + zgrid) ** 3
    radiation = model.Omega_r * (1 + zgrid) ** 4
    total = matter + radiation
    r1 = model.Omega_L + model.cos2 * total
    r2 = model.cos2 * total + 1 - model.cos2 * (om + model.Omega_r)
    r3 = r1 - model.sin2 * (2 * model.Omega_L / model.mFP2) * total
    return r1, r2, r3


def residual_diagnostics(model, om):
    z = np.linspace(0, 12, 2401)
    total = om * (1 + z) ** 3 + model.Omega_r * (1 + z) ** 4
    exact = np.array([model.E2_bim(float(x), om) for x in z])
    r1, _, r3 = ref_grids(model, om, z)
    out = {}
    for name, ref in (("R1", r1), ("R3", r3)):
        rel = (exact - ref) / ref
        window = z <= 2.33
        idx = np.flatnonzero(window)[np.argmax(np.abs(rel[window]))]
        out[name] = {"max_relative_z_le_2_33": float(rel[idx]),
                     "max_at_z": float(z[idx]),
                     "relative_at_z5": float(np.interp(5, z, rel)),
                     "relative_at_z12": float(rel[-1])}
    difference = exact - r1
    brackets = []
    for i in range(len(z) - 1):
        if difference[i] == 0 or difference[i] * difference[i + 1] < 0:
            brackets.append((float(z[i]), float(z[i + 1])))
    roots = []
    for lo, hi in brackets:
        root = brentq(lambda x: model.E2_bim(x, om) - float(ref_grids(model, om, np.array([x]))[0][0]),
                      lo, hi, xtol=1e-12, rtol=1e-13)
        roots.append(float(root))
    out["R1"]["sign_change_roots"] = roots
    out["R1"]["relative_at_z4_25"] = float((model.E2_bim(4.25, om) - ref_grids(model, om, np.array([4.25]))[0][0]) /
                                             ref_grids(model, om, np.array([4.25]))[0][0])
    delta = []
    for x in (0.0, 2.33, 4.25, 5.0, 12.0):
        tot = om * (1 + x) ** 3 + model.Omega_r * (1 + x) ** 4
        actual = 1 - model.solve_y(x, om)
        approximate = tot / (model.mFP2 - 2 * model.Omega_L)
        delta.append({"z": x, "exact": float(actual), "approximation": float(approximate),
                      "ratio_exact_over_approx": float(actual / approximate)})
    out["delta_approximation"] = delta
    return out


def fit_bao_model(model_function):
    def objective(f):
        return bao.chi2(model_function, f)
    result = minimize_scalar(objective, bounds=(20, 80), method="bounded")
    return {"f": float(result.x), "chi2": float(result.fun),
            "success": bool(result.success), "message": str(result.message)}


def bao_worker():
    bao.load_desi()
    model = Model(Omega_r=OMEGA_R_PHOTONS)
    om = model.solve_Om0()
    exact = np.array([model.E2_bim(float(x), om) for x in bao.ZG])
    r1, r2, _ = ref_grids(model, om, bao.ZG)
    bim = fit_bao_model(bao.model_from_E2(exact))
    lcdm_om, lcdm_f, lcdm_chi2 = bao.fit_lcdm()
    references = {}
    for name, grid in (("R1", r1), ("R2", r2)):
        fit = fit_bao_model(bao.model_from_E2(grid))
        references[name] = {**fit,
                            "density_shift": fit["chi2"] - lcdm_chi2,
                            "shape_residual": bim["chi2"] - fit["chi2"]}
    fixed = fit_bao_model(bao.model_from_E2(E2_lcdm(bao.ZG, om, OMEGA_R_PHOTONS)))
    delta = bim["chi2"] - lcdm_chi2
    for row in references.values():
        assert row["success"] and bim["success"]
        assert abs(row["density_shift"] + row["shape_residual"] - delta) < 1e-8
    assert abs(delta - EXPECTED["bao"]) < 2e-6, (delta, EXPECTED["bao"])
    return {"Om_bim": float(om), "Om_lcdm": float(lcdm_om), "chi2_bim": bim["chi2"],
            "chi2_lcdm": lcdm_chi2, "delta_chi2": float(delta),
            "baseline_gate_pass": True, "references": references,
            "audit_fixed_true_density": {**fixed, "bim_minus_fixed": bim["chi2"] - fixed["chi2"]},
            "residuals": residual_diagnostics(model, om)}


def sne_mu_from_grid(grid, zcut):
    integral = cumulative_trapezoid(1 / np.sqrt(grid), sne.Z_FINE, initial=0)
    distance = interp1d(sne.Z_FINE, integral, kind="cubic", fill_value="extrapolate")
    zc, zh = sne.DF["zHD"][zcut], sne.DF["zHEL"][zcut]
    dl = (1 + zh) * sne.C_H0 * distance(zc)
    return 5 * np.log10(dl) + 25


def sne_worker():
    sne.load_pantheon()
    zcut = sne.DF["zHD"] > 0.01
    model = Model(Omega_r=OMEGA_R_NU)
    om = model.solve_Om0()
    exact = np.array([model.E2_bim(float(x), om) for x in sne.Z_FINE])
    r1, r2, _ = ref_grids(model, om, sne.Z_FINE)
    mu_bim = sne_mu_from_grid(exact, zcut)
    covariance = sne.DF["COV_FULL"][np.ix_(zcut, zcut)]
    cinv = np.linalg.inv(covariance)

    def chi2_full(mu):
        residual = sne.DF["m_b_corr"][zcut] - mu
        cr = cinv @ residual
        return float(residual @ cr - np.sum(cr) ** 2 / np.sum(cinv))

    def fit_lcdm(chi2_function):
        result = minimize_scalar(lambda value: chi2_function(sne.lcdm_mu(value, zcut)),
                                 bounds=(0.2, 0.5), method="bounded", options={"xatol": 1e-12})
        return {"Om": float(result.x), "chi2": float(result.fun),
                "success": bool(result.success), "message": str(result.message)}

    schemes = {}
    for scheme, chi2_function, expected in (("full", chi2_full, EXPECTED["sne_full"]),
                                           ("diag", lambda mu: sne.chi2_diag(mu, zcut), EXPECTED["sne_diag"])):
        best = fit_lcdm(chi2_function)
        bim_chi2 = chi2_function(mu_bim)
        delta = bim_chi2 - best["chi2"]
        assert best["success"]
        assert abs(delta - expected) < 2e-6, (scheme, delta, expected)
        references = {}
        for name, grid in (("R1", r1), ("R2", r2)):
            ref_chi2 = chi2_function(sne_mu_from_grid(grid, zcut))
            references[name] = {"chi2": float(ref_chi2),
                                "density_shift": float(ref_chi2 - best["chi2"]),
                                "shape_residual": float(bim_chi2 - ref_chi2)}
            assert abs(references[name]["density_shift"] + references[name]["shape_residual"] - delta) < 1e-8
        fixed = chi2_function(sne.lcdm_mu(om, zcut))
        schemes[scheme] = {"Om_lcdm": best["Om"], "chi2_min": best["chi2"],
                           "chi2_bim": float(bim_chi2), "delta_chi2": float(delta),
                           "baseline_gate_pass": True, "references": references,
                           "audit_fixed_true_density": {"chi2": float(fixed),
                                                        "bim_minus_fixed": float(bim_chi2 - fixed)}}
    return {"N": int(zcut.sum()), "Om_bim": float(om), "schemes": schemes,
            "residuals": residual_diagnostics(model, om)}


def run_one(name):
    started = time.time()
    fp = fingerprints()
    try:
        payload = bao_worker() if name == "bao" else sne_worker()
        result_path = RUN_DIR / f"results/{name}.json"
        atomic_json(result_path, payload)
        checkpoint = {"run_id": RUN_ID, "unit": name, "status": "COMPLETE", "success": True,
                      "elapsed_seconds": time.time() - started, **fp,
                      "output": str(result_path.relative_to(RUN_DIR)), "output_sha256": sha(result_path)}
        atomic_json(RUN_DIR / f"checkpoints/{name}.json", checkpoint)
        return name, checkpoint
    except Exception as exc:
        checkpoint = {"run_id": RUN_ID, "unit": name, "status": "FAILED", "success": False,
                      "error": f"{type(exc).__name__}: {exc}", "elapsed_seconds": time.time() - started, **fp}
        atomic_json(RUN_DIR / f"checkpoints/{name}.json", checkpoint)
        raise


def valid_complete(name):
    result = RUN_DIR / f"results/{name}.json"
    checkpoint_path = RUN_DIR / f"checkpoints/{name}.json"
    if not result.is_file() or not checkpoint_path.is_file():
        return False
    checkpoint = json.loads(checkpoint_path.read_text())
    return (checkpoint.get("status") == "COMPLETE" and checkpoint.get("success") is True
            and all(checkpoint.get(k) == v for k, v in fingerprints().items())
            and checkpoint.get("output_sha256") == sha(result))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2, choices=[1, 2])
    args = parser.parse_args()
    started = time.time()
    pending = [name for name in ("bao", "sne") if not valid_complete(name)]
    print(f"{RUN_ID} pending={pending}; resume skips={[n for n in ('bao','sne') if valid_complete(n)]}", flush=True)
    if pending:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = [pool.submit(run_one, name) for name in pending]
            for future in futures:
                print("UNIT_COMPLETE", future.result(), flush=True)
    payloads = {name: json.loads((RUN_DIR / f"results/{name}.json").read_text()) for name in ("bao", "sne")}
    assert all(valid_complete(name) for name in ("bao", "sne"))
    final = {"run_id": RUN_ID, "status": "COMPLETE", "success": True,
             "elapsed_seconds": time.time() - started, "fingerprints": fingerprints(),
             "baseline_gates": EXPECTED, "results": payloads,
             "scientific_pass": False, "article_edited": False}
    atomic_json(RUN_DIR / "results/effective_reference.json", final)
    print(json.dumps({"status": "COMPLETE", "bao_delta": payloads["bao"]["delta_chi2"],
                      "sne_full_delta": payloads["sne"]["schemes"]["full"]["delta_chi2"],
                      "sne_diag_delta": payloads["sne"]["schemes"]["diag"]["delta_chi2"],
                      "elapsed_seconds": final["elapsed_seconds"]}, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
