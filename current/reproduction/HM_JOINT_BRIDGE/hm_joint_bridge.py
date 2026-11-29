#!/usr/bin/env python3
"""Focused H&M-convention joint comparator for article A.

No MCMC. The module uses the reviewed CANDIDATE_A implementation without
modifying it. See FROZEN_JOINT_SPEC.md for the scientific scope.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import interp1d
from scipy.optimize import minimize

WORK = Path(__file__).resolve().parent
CANDIDATE = WORK.parent / "CANDIDATE_A"
sys.path.insert(0, str(CANDIDATE / "src"))
sys.path.insert(0, str(CANDIDATE / "src" / "probes"))

from core import Model, C_KM_S_MPC
import probes.cmb as C
import probes.bao as B
import probes.sne as S

DATA = CANDIDATE / "data"
RESULTS = WORK / "results"
RESULTS.mkdir(exist_ok=True)

SOURCE_FILES = [
    CANDIDATE / "src/core.py",
    CANDIDATE / "src/probes/cmb.py",
    CANDIDATE / "src/probes/bao.py",
    CANDIDATE / "src/probes/sne.py",
    WORK / "hm_joint_bridge.py",
    WORK / "merge_workers.py",
    WORK / "FROZEN_JOINT_SPEC.md",
]
DATA_FILES = [
    DATA / "desi_gaussian_bao_ALL_GCcomb_mean.txt",
    DATA / "desi_gaussian_bao_ALL_GCcomb_cov.txt",
    DATA / "Pantheon+SH0ES.dat",
    DATA / "Pantheon+SH0ES_STAT+SYS.cov",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def source_signature() -> dict[str, str]:
    return {str(p.relative_to(WORK.parent)): sha256(p) for p in SOURCE_FILES}


def data_signature() -> dict[str, str]:
    return {str(p.relative_to(WORK.parent)): sha256(p) for p in DATA_FILES}


def radiation_any(z, h):
    """Vectorized form of the reviewed scalar radiation_density()."""
    zp1 = 1.0 + np.asarray(z)
    photons = C.OMEGA_GAMMA_H2 / h ** 2 * zp1 ** 4
    full = C.OMEGA_R_H2 / h ** 2 * zp1 ** 4
    return np.where(zp1 <= C.Z_NR, photons, full)


def neutrino_any(z, h):
    """Vectorized form of the reviewed scalar nu_density()."""
    zp1 = 1.0 + np.asarray(z)
    return np.where(zp1 <= C.Z_NR, C.OMEGA_NU / h ** 2 * zp1 ** 3, 0.0)


def omega_ng_any(z, Om, h):
    return Om * (1.0 + np.asarray(z)) ** 3 + radiation_any(z, h) + neutrino_any(z, h)


class JointPipeline:
    def __init__(self) -> None:
        B.load_desi()
        self.bao_obs = list(B.OBS)
        self.bao_cinv = np.array(B.CINV)
        self.bao_z = np.array([r[0] for r in self.bao_obs])
        self.bao_kind = np.array([r[1] for r in self.bao_obs])
        self.bao_value = np.array([r[2] for r in self.bao_obs])

        S.load_pantheon()
        self.sne_mask = S.DF["zHD"] > 0.023
        self.sne_n = int(self.sne_mask.sum())
        self.sne_cov = S.DF["COV_FULL"][np.ix_(self.sne_mask, self.sne_mask)]
        self.sne_cinv = np.linalg.inv(self.sne_cov)
        self.sne_cinv_sum = float(self.sne_cinv.sum())
        self.sne_zd = S.DF["zHD"][self.sne_mask]
        self.sne_zh = S.DF["zHEL"][self.sne_mask]
        self.sne_mb = S.DF["m_b_corr"][self.sne_mask]

    @staticmethod
    def check_e2(values: np.ndarray) -> None:
        if not np.all(np.isfinite(values)) or np.any(values <= 0.0):
            raise ValueError("non-finite or non-positive E2 on distance grid")

    def bao_chi2(self, E2: np.ndarray, h: float, wm_full: float, wb: float) -> float:
        self.check_e2(E2)
        zg = B.ZG
        ic = cumulative_trapezoid(1.0 / np.sqrt(E2), zg, initial=0.0)
        Ei = interp1d(zg, E2, kind="cubic")
        DMi = interp1d(zg, ic, kind="cubic")
        DH = 1.0 / np.sqrt(Ei(self.bao_z))
        DM = DMi(self.bao_z)
        pred = []
        for z, kind, dm, dh in zip(self.bao_z, self.bao_kind, DM, DH):
            if kind == "DM":
                pred.append(dm)
            elif kind == "DH":
                pred.append(dh)
            elif kind == "DV":
                pred.append((z * dm ** 2 * dh) ** (1.0 / 3.0))
            else:
                raise ValueError(f"unknown BAO quantity {kind}")
        rd = 147.05 * (wb / 0.02236) ** (-0.13) * (wm_full / 0.1432) ** (-0.23)
        scale = C_KM_S_MPC / (100.0 * h * rd)
        residual = self.bao_value - scale * np.asarray(pred)
        return float(residual @ self.bao_cinv @ residual)

    def sne_chi2(self, E2: np.ndarray) -> float:
        self.check_e2(E2)
        zg = S.Z_FINE
        ic = cumulative_trapezoid(1.0 / np.sqrt(E2), zg, initial=0.0)
        DMi = interp1d(zg, ic, kind="cubic", fill_value="extrapolate")
        dl = (1.0 + self.sne_zh) * S.C_H0 * DMi(self.sne_zd)
        if np.any(dl <= 0.0) or not np.all(np.isfinite(dl)):
            raise ValueError("invalid SNe luminosity distance")
        mu = 5.0 * np.log10(dl) + 25.0
        residual = self.sne_mb - mu
        cr = self.sne_cinv @ residual
        return float(residual @ cr - cr.sum() ** 2 / self.sne_cinv_sum)

    def lcdm(self, p: np.ndarray) -> dict:
        wm, h, wb = map(float, p)
        Om = wm / h ** 2
        OL = 1.0 - Om - C.radiation_density(0.0, h) - C.OMEGA_NU / h ** 2

        def E2fun(z):
            return omega_ng_any(z, Om, h) + OL

        cmb_vec = C.vec_lcdm(wm, h, wb)
        cmb = C.chi2(cmb_vec)
        bao = self.bao_chi2(E2fun(B.ZG), h, wm + C.OMEGA_NU, wb)
        sne = self.sne_chi2(E2fun(S.Z_FINE))
        return {"model": "LCDM", "wm": wm, "h": h, "wb": wb,
                "Om": Om, "OL": OL, "parts": {"CMB": cmb, "BAO": bao, "SNe": sne},
                "total": cmb + bao + sne, "cmb_vector": cmb_vec.tolist()}

    def bimetric(self, p: np.ndarray, mfp: float = 25.0) -> dict:
        h, wb, OL, theta = map(float, p)
        model = Model(theta_deg=theta, mFP_H0=mfp, alpha=0.0, beta=3.0, Omega_L=OL)
        cmb_vec, Om = C.vec_bimetric_m(model, h, wb, "quartic")
        cmb = C.chi2(cmb_vec)
        yspl = C._y_spline(model, Om, h)

        def E2fun(z):
            dy = 1.0 - yspl(z)
            ODE = (model.Omega_L - model.sin2 * model.mFP2 * dy
                   * (1.0 + model.alpha * dy + model.beta / 3.0 * dy ** 2))
            return omega_ng_any(z, Om, h) + ODE

        bao = self.bao_chi2(E2fun(B.ZG), h, Om * h ** 2 + C.OMEGA_NU, wb)
        sne = self.sne_chi2(E2fun(S.Z_FINE))
        return {"model": "bimetric", "theta": theta, "OL": OL, "mFP_H0": mfp,
                "alpha": 0.0, "beta": 3.0, "h": h, "wb": wb, "Om": Om,
                "parts": {"CMB": cmb, "BAO": bao, "SNe": sne},
                "total": cmb + bao + sne, "cmb_vector": cmb_vec.tolist()}


def valid_lcdm(p: np.ndarray) -> bool:
    wm, h, wb = p
    return 0.10 < wm < 0.20 and 0.55 < h < 0.85 and 0.018 < wb < 0.026


def valid_bim(p: np.ndarray) -> bool:
    h, wb, OL, theta = p
    return (0.55 < h < 0.85 and 0.018 < wb < 0.026
            and 0.66 < OL < 0.74 and 2.0 < theta < 14.0)


def atomic_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n")
    os.replace(tmp, path)


def optimize(pipe: JointPipeline, model: str, starts: list[list[float]],
             mfp: float = 25.0, checkpoint_tag: str | None = None,
             fixed_benchmark: bool = False) -> dict:
    runs = []
    resume_notes = []
    signature = {"source_sha256": source_signature(), "data_sha256": data_signature()}
    progress_path = WORK / "work" / f"{checkpoint_tag}.progress.json" if checkpoint_tag else None
    for start in starts:
        original_x0 = np.asarray(start, dtype=float)
        x0 = original_x0.copy()
        resume_note = None
        if progress_path and progress_path.exists():
            old = json.loads(progress_path.read_text())
            if old.get("signature") != signature:
                raise SystemExit("checkpoint source/data signature mismatch; refusing resume")
            if (old.get("model") != model or old.get("mfp") != mfp
                    or old.get("fixed_benchmark") != fixed_benchmark):
                raise SystemExit("checkpoint model/mass/benchmark identity mismatch; refusing resume")
            if (old.get("complete")
                    and old.get("final_record", {}).get("success")):
                raise SystemExit("checkpoint is complete and converged; refusing duplicate run")
            # A process may have ended at the optimizer iteration limit. That is
            # not a converged result and is eligible for an explicit restart.
            if old.get("best_x") is not None:
                x0 = np.asarray(old["best_x"], dtype=float)
                resume_note = ("fresh Nelder-Mead simplex from best saved point; "
                               "the previous simplex state is not claimed to be restored")
        resume_notes.append(resume_note)
        state = {"evaluations": 0, "best_x": None, "best_fun": np.inf,
                 "started_unix": time.time()}
        t0 = time.time()

        def save_progress(complete=False, record=None):
            if not progress_path:
                return
            payload = {"model": model, "mfp": mfp, "fixed_benchmark": fixed_benchmark,
                       "original_start": original_x0.tolist(), "active_start": x0.tolist(),
                       "signature": signature, "resume_note": resume_note,
                       "evaluations": state["evaluations"], "best_x": state["best_x"],
                       "best_fun": state["best_fun"], "elapsed_seconds": time.time() - t0,
                       "complete": complete, "final_record": record}
            atomic_json(progress_path, payload)

        def track(p, value):
            state["evaluations"] += 1
            if np.isfinite(value) and value < state["best_fun"]:
                state["best_x"] = np.asarray(p, dtype=float).tolist()
                state["best_fun"] = float(value)
            if checkpoint_tag and state["evaluations"] % 20 == 0:
                save_progress()

        if model == "LCDM":
            def objective(p):
                if not valid_lcdm(p):
                    value = 1e10
                else:
                    try:
                        value = pipe.lcdm(p)["total"]
                    except (ValueError, FloatingPointError):
                        value = 1e10
                track(p, value)
                return value
        else:
            def objective(p):
                if fixed_benchmark:
                    if len(p) != 2:
                        raise ValueError("fixed benchmark optimizes only h and wb")
                    full_p = np.array([p[0], p[1], 0.699, 6.1])
                else:
                    full_p = p
                if not valid_bim(full_p):
                    value = 1e10
                else:
                    try:
                        value = pipe.bimetric(full_p, mfp=mfp)["total"]
                    except (ValueError, FloatingPointError):
                        value = 1e10
                track(p, value)
                return value
        res = minimize(objective, x0, method="Nelder-Mead",
                       options={"xatol": 1e-8, "fatol": 1e-9, "maxiter": 700})
        record = {"original_start": original_x0.tolist(), "start": x0.tolist(),
                  "x": res.x.tolist(),
                  "evaluation_x": ([float(res.x[0]), float(res.x[1]), 0.699, 6.1]
                                   if fixed_benchmark else res.x.tolist()),
                  "fixed_benchmark": fixed_benchmark, "fun": float(res.fun),
                  "success": bool(res.success), "status": int(res.status),
                  "message": str(res.message), "nit": int(res.nit), "nfev": int(res.nfev),
                  "seconds": time.time() - t0, "resume_note": resume_note}
        if model == "LCDM":
            record["result"] = pipe.lcdm(res.x)
        else:
            evaluation_x = np.asarray(record["evaluation_x"], dtype=float)
            record["result"] = pipe.bimetric(evaluation_x, mfp=mfp)
        runs.append(record)
        save_progress(complete=True, record=record)
        print(json.dumps({"model": model, "mfp": mfp, "start": x0.tolist(),
                          "fun": record["fun"], "success": record["success"],
                          "nfev": record["nfev"], "seconds": record["seconds"],
                          "checkpoint": str(progress_path) if progress_path else None}), flush=True)
    best = min(runs, key=lambda r: r["fun"])
    return {"best": best, "runs": runs, "resume_notes": resume_notes}


def write_result(path: Path, payload: dict) -> None:
    if path.exists():
        raise SystemExit(f"refusing to overwrite existing result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n")
    os.replace(tmp, path)


def base_payload(stage: str) -> dict:
    return {"schema": "hm_joint_bridge_v1", "stage": stage,
            "scientific_status": "FOCUSED_COMPARATOR_NOT_HM_REPRODUCTION",
            "mcmc": False, "source_sha256": source_signature(),
            "data_sha256": data_signature()}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["smoke", "lcdm", "benchmark", "optimum", "mfp", "worker"])
    parser.add_argument("--optimum", help="JSON result containing the optimum stage")
    parser.add_argument("--out", help="output JSON path relative to the work directory")
    parser.add_argument("--model", choices=["LCDM", "bimetric"])
    parser.add_argument("--start", help="JSON list of worker start parameters")
    parser.add_argument("--tag", help="unique worker/checkpoint tag")
    parser.add_argument("--mfp", type=float, default=25.0)
    parser.add_argument("--fixed-benchmark", action="store_true")
    args = parser.parse_args()
    out = WORK / (args.out or (f"results/{args.tag}.json" if args.stage == "worker"
                              else f"results/{args.stage}.json"))
    pipe = JointPipeline()

    if args.stage == "worker":
        if not args.model or not args.start or not args.tag:
            raise SystemExit("worker requires --model, --start and --tag")
        start = json.loads(args.start)
        result = optimize(pipe, args.model, [start], mfp=args.mfp,
                          checkpoint_tag=args.tag, fixed_benchmark=args.fixed_benchmark)
        payload = base_payload("worker")
        payload.update({"worker_tag": args.tag, "model": args.model,
                        "mfp": args.mfp, "fixed_benchmark": args.fixed_benchmark,
                        "result": result})
        write_result(out, payload)
        print(json.dumps({"worker": args.tag, "output": str(out),
                          "fun": result["best"]["fun"],
                          "success": result["best"]["success"]}, indent=2))
        return 0

    if args.stage == "smoke":
        current = json.loads((CANDIDATE / "results/summary.json").read_text())
        _, _, _, _, benchmark_vec = C.fit_bimetric(6.1)
        benchmark_chi2 = C.chi2(benchmark_vec)
        expected = current["cmb_scan"]["6.1"]["chi2"]
        checks = {
            "bao_covariance_13x13": pipe.bao_cinv.shape == (13, 13),
            "sne_1371_at_zHD_0.023": pipe.sne_n == 1371,
            "current_cmb_benchmark_identity": abs(benchmark_chi2 - expected) < 2e-5,
            "pantheon_rows_1701": len(S.DF["zHD"]) == 1701,
        }
        payload = base_payload("smoke")
        payload.update({"checks": checks, "benchmark_cmb_chi2": benchmark_chi2,
                        "current_summary_chi2": expected,
                        "all_passed": all(checks.values())})
        write_result(out, payload)
        print(json.dumps(payload, indent=2))
        return 0 if all(checks.values()) else 1

    if args.stage == "lcdm":
        starts = [[0.142, 0.684, 0.0225], [0.144, 0.676, 0.02237],
                  [0.138, 0.700, 0.0224]]
        result = optimize(pipe, "LCDM", starts)
        payload = base_payload("lcdm")
        payload.update(result)
    elif args.stage == "benchmark":
        starts = [[0.6870, 0.02236], [0.6869, 0.02237], [0.6900, 0.02240]]
        result = optimize(pipe, "bimetric", starts, mfp=25.0, fixed_benchmark=True)
        payload = base_payload("benchmark")
        payload.update(result)
    elif args.stage == "optimum":
        starts = [[0.6870, 0.02236, 0.699, 6.1],
                  [0.6901, 0.02237, 0.7027, 6.86],
                  [0.6866, 0.02242, 0.6951, 5.0]]
        result = optimize(pipe, "bimetric", starts, mfp=25.0)
        payload = base_payload("optimum")
        payload.update(result)
    else:
        if not args.optimum:
            raise SystemExit("--optimum is required for the mfp stage")
        opt = json.loads((WORK / args.optimum).read_text())
        best = opt["best"]["result"]
        center = [best["h"], best["wb"], best["OL"], best["theta"]]
        result = {}
        for mfp in (15.0, 45.0, 100.0):
            result[str(mfp)] = optimize(pipe, "bimetric", [center], mfp=mfp)
        payload = base_payload("mfp")
        payload.update({"center_from": args.optimum, "results_by_mfp": result})

    write_result(out, payload)
    print(json.dumps({"stage": args.stage, "output": str(out),
                      "best_fun": payload.get("best", {}).get("fun"),
                      "best_success": payload.get("best", {}).get("success")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
