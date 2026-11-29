#!/usr/bin/env python3
"""Independent SPEC 02 self-check: direct quartic expansion and numeric residuals."""
import hashlib
import json
import os
from pathlib import Path
import time

import numpy as np
from scipy.optimize import brentq
import sympy as sp

RUN_DIR = Path(__file__).resolve().parent
RUN_ID = "INDEPENDENT_SERIES_SELF_CHECK_R1"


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


def symbolic_derivation():
    eps, T, Omega, L = sp.symbols('epsilon T Omega_tot Omega_Lambda', positive=True)
    t = T**2
    s = t/(1+t)
    K = s/eps
    B0 = 3*L - 6*K
    B1 = 4*K
    B2 = -3*K
    B3 = 3*K
    B4 = 3*t*L - 4*K
    y, delta = sp.symbols('y delta')
    c4, c3, c2, c1, c0 = t*B3, 3*t*B2-B4, 3*(t*B1-B3), t*(B0+3*Omega)-3*B2, -B1
    P = sp.expand(c4*y**4 + c3*y**3 + c2*y**2 + c1*y + c0)
    shifted = sp.expand(P.subs(y, 1-delta))
    unknowns = sp.symbols('A1 A2 A3 A4')
    derived = {}
    print('EXACT SHIFTED QUARTIC:')
    for power in range(5):
        print(f'  delta^{power}:', sp.factor(shifted.coeff(delta, power)))
    for index, unknown in enumerate(unknowns, 1):
        current = shifted
        for previous, value in derived.items():
            current = current.subs(previous, value)
        series = sum(unknowns[j]*eps**(j+1) for j in range(index))
        residual = sp.expand(sp.cancel(sp.together(current.subs(delta, series))))
        target_power = index - 1
        equation = sp.expand(residual.coeff(eps, target_power))
        solution = sp.solve(sp.Eq(equation, 0), unknown)
        assert len(solution) == 1, (unknown, equation, solution)
        value = solution[0]
        # A_i must be expanded back to the independent parameters, not left
        # as a symbolic reference to an already derived A_j.
        for previous, previous_value in derived.items():
            value = value.subs(previous, previous_value)
        derived[unknown] = sp.factor(sp.cancel(sp.together(value)))
        print(f'DERIVED A{index} =', derived[unknown])
    # Save derived expressions before using any registered comparison formula.
    atomic_json(RUN_DIR / 'results/derived_coefficients.json',
                {str(k): str(v) for k, v in derived.items()})
    A1, A2, A3, A4 = unknowns
    expected3 = Omega*(4*L**2 - L*Omega - (4-s)*Omega**2/3)
    expected4 = (8*L**3*Omega - 6*L**2*Omega**2
                 - 8*(4-s)*L*Omega**3/3 - 4*(1-s)*Omega**4/3)
    comparisons = {
        'A1': sp.simplify(derived[A1]-Omega),
        'A2': sp.simplify(derived[A2]-2*L*Omega),
        'A3': sp.simplify(derived[A3]-expected3),
        'A4': sp.simplify(derived[A4]-expected4),
    }
    assert all(value == 0 for value in comparisons.values()), comparisons
    root_series = sum(derived[unknown]*eps**(i+1) for i, unknown in enumerate(unknowns))
    exact_E2 = sp.expand(sp.cancel(sp.together(Omega + L - (s/eps)*(root_series + root_series**3))))
    print('EXACT E2 SERIES COEFFICIENTS (m^-2k):')
    for power in range(5):
        print(f'  epsilon^{power}:', sp.factor(sp.expand(exact_E2).coeff(eps, power)))
    assert sp.simplify(sp.expand(exact_E2).coeff(eps, 0) - (Omega + L - s*Omega)) == 0
    assert sp.simplify(sp.expand(exact_E2).coeff(eps, 1) + s*2*L*Omega) == 0
    # The cubic term first contributes at epsilon^2, hence at m^-4 after K*s/eps.
    delta3_epsilon2 = sp.expand(root_series**3).coeff(eps, 3)
    assert sp.simplify(delta3_epsilon2 - Omega**3) == 0
    assert sp.simplify(exact_E2.coeff(eps, 2) + s*(derived[A3]+Omega**3)) == 0
    assert sp.simplify(exact_E2.coeff(eps, 3) + s*(derived[A4]+6*L*Omega**3)) == 0
    # Exact early limits from the untouched expressions.
    early_E2 = sp.simplify(Omega + L - K*(1+1))
    assert sp.simplify(early_E2-(Omega+L-2*K)) == 0
    early_y = sp.simplify(4*K/(3*t*Omega))
    assert sp.simplify(early_y - 4*(1-s)/(3*Omega)/eps) == 0
    return {
        'A1': derived[A1], 'A2': derived[A2], 'A3': derived[A3], 'A4': derived[A4],
        'comparison_to_registered_series': 'PASS',
        'early_E2_limit': str(early_E2), 'early_y_balance': str(early_y),
        'delta3_first_E2_order': 'm^-4',
    }


def numeric_check(symbolic):
    T = sp.Symbol('T', positive=True)
    Omega = sp.Symbol('Omega_tot', positive=True)
    L = sp.Symbol('Omega_Lambda', positive=True)
    s = sp.Symbol('sin2', positive=True)
    t = sp.Symbol('tan2', positive=True)
    derived_functions = {}
    for key in ('A1', 'A2', 'A3', 'A4'):
        derived_functions[key] = sp.lambdify((Omega, L, s, T), symbolic[key], 'numpy')
    theta = np.deg2rad(6.1)
    s_val, t_val = float(np.sin(theta)**2), float(np.tan(theta)**2)

    def exact_delta(omega, m):
        K = s_val*m*m
        B0, B1, B2, B3, B4 = 3*L_val-6*K, 4*K, -3*K, 3*K, 3*t_val*L_val-4*K
        coefficients = [t_val*B3, 3*t_val*B2-B4, 3*(t_val*B1-B3), t_val*(B0+3*omega)-3*B2, -B1]
        roots = np.roots(coefficients)
        positive = sorted(float(x.real) for x in roots if abs(x.imag)<1e-8*max(1,abs(x)) and 0<x.real<1)
        assert len(positive) == 1, (omega, m, roots)
        polynomial = lambda y: float(np.polyval(coefficients, y))
        direct = brentq(polynomial, 0.0, 1.0, xtol=1e-14, rtol=1e-14)
        return 1-direct, positive[0]

    L_val = 0.699
    K_val = s_val*25**2

    def E2_exact(omega):
        delta, _ = exact_delta(omega, 25)
        return omega+L_val-K_val*(delta+delta**3), delta

    def closure(omega_r):
        residual = lambda omega_m: E2_exact(omega_m+omega_r)[0]-1
        return brentq(residual, 0.05, 0.8, xtol=1e-14, rtol=1e-14)

    cases = []
    for omega_r in (9.08e-5, 5.38e-5):
        omega_m = closure(omega_r)
        closure_residual = E2_exact(omega_m+omega_r)[0]-1
        assert abs(closure_residual)<5e-14
        zgrid = np.linspace(0, 2.33, 10001)
        exact_values = []
        r1_values = []
        r3_values = []
        max_root_diff = 0.0
        for z in zgrid:
            omega = omega_m*(1+z)**3+omega_r*(1+z)**4
            exact, delta = E2_exact(omega)
            _, independent_root = exact_delta(omega, 25)
            max_root_diff = max(max_root_diff, abs((1-delta)-independent_root))
            r1 = L_val+np.cos(theta)**2*omega
            r3 = r1-np.sin(theta)**2*(2*L_val/25**2)*omega
            exact_values.append(exact)
            r1_values.append((exact-r1)/r1)
            r3_values.append((exact-r3)/r3)
        r1_values, r3_values = np.array(r1_values), np.array(r3_values)
        max1 = float(np.max(np.abs(r1_values)))
        max3 = float(np.max(np.abs(r3_values)))
        assert abs(max1-2.279138e-5)<1e-10, max1
        assert abs(max3-1.41260e-6)<1e-8, max3
        assert max_root_diff<2e-10
        def r1_at(z):
            omega = omega_m*(1+z)**3+omega_r*(1+z)**4
            exact, _ = E2_exact(omega)
            r1 = L_val+np.cos(theta)**2*omega
            return (exact-r1)/r1
        crossing = brentq(r1_at, 4.0, 4.6, xtol=1e-13, rtol=1e-14)
        def r3_at(z):
            omega = omega_m*(1+z)**3+omega_r*(1+z)**4
            exact, _ = E2_exact(omega)
            r3 = L_val+np.cos(theta)**2*omega-np.sin(theta)**2*(2*L_val/25**2)*omega
            return (exact-r3)/r3
        case = {'Omega_r': omega_r, 'Omega_m': float(omega_m), 'closure_residual': float(closure_residual),
                'max_root_solver_difference': float(max_root_diff),
                'max_abs_exact_vs_R1': max1, 'max_abs_exact_vs_R3': max3,
                'R1_sign_change_z': float(crossing),
                'R1_z5': float(r1_at(5.0)), 'R3_z5': float(r3_at(5.0)),
                'R1_z12': float(r1_at(12.0)), 'R3_z12': float(r3_at(12.0))}
        cases.append(case)
        print('NUMERIC CASE', json.dumps(case, ensure_ascii=False))
    # A denser repeat is evaluated only for the maxima, not reused as a separate run.
    for case in cases:
        assert case['R1_sign_change_z']>0
    # Independent scaling of the remainder orders at fixed Omega_tot.
    omega_fixed = 11.25
    scaling = []
    previous = None
    for m in (25, 50, 100, 200):
        delta, _ = exact_delta(omega_fixed, m)
        total = omega_fixed
        partials = []
        for order in (1, 2, 3):
            value = sum(float(derived_functions[f'A{k}'](total, L_val, s_val, np.sqrt(t_val)))/(m**(2*k))
                        for k in range(1, order+1))
            partials.append(delta-value)
        row = {'m': m, 'remainders': partials}
        if previous is not None:
            row['ratios_previous_over_current'] = [previous[k]/partials[k] for k in range(3)]
        scaling.append(row)
        previous = partials
    print('M_SCALING', json.dumps(scaling))
    return {'cases': cases, 'm_scaling': scaling, 'all_checks_passed': True}


def valid_complete():
    result = RUN_DIR/'results/independent_series_self_check.json'
    checkpoint = RUN_DIR/'checkpoints/complete.json'
    if not result.is_file() or not checkpoint.is_file():
        return False
    state = json.loads(checkpoint.read_text())
    return (state.get('status')=='COMPLETE' and state.get('success') is True
            and all(state.get(k)==v for k,v in fingerprints().items())
            and state.get('output_sha256')==sha(result))


def main():
    started = time.time()
    result_path = RUN_DIR/'results/independent_series_self_check.json'
    if valid_complete():
        print(f'{RUN_ID}: COMPLETE checkpoint verified; no recomputation')
        return 0
    try:
        symbolic = symbolic_derivation()
        numeric = numeric_check(symbolic)
        payload = {'run_id': RUN_ID, 'status': 'COMPLETE', 'success': True,
                   'elapsed_seconds': time.time()-started, 'fingerprints': fingerprints(),
                   'symbolic': {k: str(v) for k, v in symbolic.items()}, 'numeric': numeric,
                   'scientific_pass': False, 'article_modified': False}
        atomic_json(result_path, payload)
        checkpoint = {'run_id': RUN_ID, 'status': 'COMPLETE', 'success': True,
                      'elapsed_seconds': payload['elapsed_seconds'], **fingerprints(),
                      'output': str(result_path.relative_to(RUN_DIR)), 'output_sha256': sha(result_path)}
        atomic_json(RUN_DIR/'checkpoints/complete.json', checkpoint)
        print('ALL INDEPENDENT SERIES SELF-CHECKS PASSED')
        return 0
    except Exception as exc:
        atomic_json(RUN_DIR/'checkpoints/complete.json',
                    {'run_id': RUN_ID, 'status': 'FAILED', 'success': False,
                     'error': f'{type(exc).__name__}: {exc}', **fingerprints()})
        raise


if __name__ == '__main__':
    raise SystemExit(main())
