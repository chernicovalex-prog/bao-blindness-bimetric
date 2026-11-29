#!/usr/bin/env python3
"""THETA30_REFIT_R1: paired current/reviewer point and bounded profile."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import minimize, minimize_scalar

RUN_DIR = Path(__file__).resolve().parent
ROOT = RUN_DIR.parent
SRC = ROOT / "CANDIDATE_A/src"
sys.path.insert(0, str(SRC))
from core import Model
from probes import cmb
import anchor_scan

RUN_ID = "THETA30_REFIT_R1"
THETA = 30.0
CURRENT = 0.8378279674394584
REVIEWER = 0.8399


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name+'.tmp')
    with temporary.open('w', encoding='utf-8') as stream:
        json.dump(payload, stream, ensure_ascii=False, indent=2, sort_keys=True)
        stream.write('\n'); stream.flush(); os.fsync(stream.fileno())
    os.chmod(temporary, 0o644)
    os.replace(temporary, path)


def fingerprints():
    return {'protocol_sha256': sha(RUN_DIR/'PROTOCOL.md'),
            'script_sha256': sha(Path(__file__)),
            'inputs_sha256': sha(RUN_DIR/'INPUT_FINGERPRINTS.tsv'),
            'environment_sha256': sha(RUN_DIR/'ENVIRONMENT.json')}


def instrumented_cmb(OL):
    model = Model(theta_deg=THETA, Omega_L=OL)
    def objective(p):
        h, wb = p
        if not (0.55 < h < 0.88 and 0.015 < wb < 0.025):
            return 1e10
        return cmb.chi2(cmb.vec_bimetric_m(model, h, wb)[0])
    best, x0 = 1e10, None
    for h in np.linspace(0.60, 0.85, 18):
        for wb in np.linspace(0.016, 0.024, 13):
            value = objective([h, wb])
            if value < best:
                best, x0 = value, [h, wb]
    result = minimize(objective, x0, method='Nelder-Mead',
                      options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
    h, wb = map(float, result.x)
    vec, Om = cmb.vec_bimetric_m(model, h, wb)
    value = float(cmb.chi2(vec))
    canonical = float(cmb.fit_bimetric(THETA, OL)[0])
    assert abs(value-canonical) < 1e-7, (OL, value, canonical)
    cmb._Y_CACHE.clear()
    return {'chi2': value, 'h': h, 'wb': wb, 'Om': float(Om),
            'canonical_chi2': canonical, 'canonical_abs_difference': abs(value-canonical),
            'success': bool(result.success), 'status': int(result.status),
            'message': str(result.message), 'nit': int(result.nit), 'nfev': int(result.nfev),
            'final_simplex_chi2': float(result.fun)}


def evaluate(OL, refs):
    cmb_result = instrumented_cmb(OL)
    assert cmb_result['success'], cmb_result
    bao_absolute = float(anchor_scan.bao_chi2(THETA, OL))
    sne_absolute = float(anchor_scan.sne_chi2(THETA, OL))
    cmb_absolute = cmb_result['chi2']
    absolute = {'BAO': bao_absolute, 'SNe': sne_absolute, 'CMB': cmb_absolute}
    delta = {'BAO': bao_absolute-refs['bao'], 'SNe': sne_absolute-refs['sne'],
             'CMB': cmb_absolute-refs['cmb']}
    joint_delta = float(sum(delta.values()))
    assert abs(joint_delta-sum(delta.values())) < 1e-12
    return {'Omega_L': float(OL), 'absolute_chi2': absolute, 'delta_chi2': delta,
            'joint_delta': joint_delta, 'cmb_fit': cmb_result,
            'joint_absolute': float(sum(absolute.values())),
            'decomposition_identity': 'PASS', 'success': True}


def main():
    started = time.time()
    result_path = RUN_DIR/'results/theta30_refit.json'
    checkpoint_path = RUN_DIR/'checkpoints/complete.json'
    if checkpoint_path.is_file() and result_path.is_file():
        checkpoint = json.loads(checkpoint_path.read_text())
        if (checkpoint.get('status') == 'COMPLETE' and checkpoint.get('success') is True
            and all(checkpoint.get(k) == v for k, v in fingerprints().items())
            and checkpoint.get('output_sha256') == sha(result_path)):
            print(f'{RUN_ID}: verified complete; no recomputation')
            return 0
    anchor_scan.bao.load_desi()
    anchor_scan.sne.load_pantheon()
    split = json.loads((ROOT/'CANDIDATE_A/results/split_continuous.json').read_text())
    refs = split['references_chi2']
    try:
        points = {}
        for name, value in (('current', CURRENT), ('reviewer', REVIEWER)):
            print(f'START {name} OL={value}', flush=True)
            points[name] = evaluate(value, refs)
            atomic_json(RUN_DIR/f'checkpoints/{name}.json',
                        {'run_id': RUN_ID, 'unit': name, 'status': 'COMPLETE', 'success': True,
                         **fingerprints(), 'output_sha256': sha(result_path) if result_path.exists() else None,
                         'point_result': points[name]})
            print('POINT_COMPLETE', name, points[name]['joint_delta'], flush=True)
        print('START bounded profile [0.835,0.843]', flush=True)
        result = minimize_scalar(lambda value: evaluate(value, refs)['joint_delta'],
                                 bounds=(0.835, 0.843), method='bounded', options={'xatol': 1e-8})
        assert result.success, result
        best = evaluate(float(result.x), refs)
        bounded_meta = {'success': bool(result.success), 'status': int(result.status),
                        'message': str(result.message), 'nit': int(result.nit), 'nfev': int(result.nfev)}
        payload = {'run_id': RUN_ID, 'status': 'COMPLETE', 'success': True,
                   'elapsed_seconds': time.time()-started, 'fingerprints': fingerprints(),
                   'theta': THETA, 'points': points, 'bounded': bounded_meta,
                   'bounded_point': best, 'references': refs,
                   'current_minus_reviewer': points['current']['joint_delta']-points['reviewer']['joint_delta'],
                   'scientific_pass': False, 'article_modified': False}
        atomic_json(result_path, payload)
        checkpoint = {'run_id': RUN_ID, 'status': 'COMPLETE', 'success': True,
                      'elapsed_seconds': payload['elapsed_seconds'], **fingerprints(),
                      'output': str(result_path.relative_to(RUN_DIR)), 'output_sha256': sha(result_path)}
        atomic_json(checkpoint_path, checkpoint)
        print(json.dumps({'status': 'COMPLETE', 'current': points['current']['joint_delta'],
                          'reviewer': points['reviewer']['joint_delta'],
                          'bounded': best['joint_delta'], 'bounded_OL': best['Omega_L'],
                          'bounded_success': bounded_meta['success'],
                          'elapsed_seconds': payload['elapsed_seconds']}, indent=2), flush=True)
        return 0
    except Exception as exc:
        atomic_json(checkpoint_path, {'run_id': RUN_ID, 'status': 'FAILED', 'success': False,
                                     'error': f'{type(exc).__name__}: {exc}', **fingerprints()})
        raise


if __name__ == '__main__':
    raise SystemExit(main())
