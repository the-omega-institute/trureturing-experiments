"""Finite controls for an external-parent resonance with literal global N.

Python >=3.12; the r615 exact cell integrator also requires sympy/flint.
These tests neither construct original roots nor verify Lean declarations.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
spec = spec_from_file_location('finite_cells', ROOT/'r615/integrated_return.py')
cells = module_from_spec(spec)
spec.loader.exec_module(cells)
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def sb_first(a, b):
    left, right = (0, 1), (1, 1)
    steps = 0
    while True:
        h, s = left[0]+right[0], left[1]+right[1]
        t = F(h, s)
        steps += 1
        if a <= t <= b:
            return (h, s), left, right, steps
        if t < a:
            left = h, s
        else:
            right = h, s


def family(k):
    s = 4*k+1
    theta = F(k, s)
    return s, theta, theta-F(1, 16*s*s), theta+F(1, 8*s)


def control_case(q, qp, k, integrate=True):
    s, theta, a, b = family(k)
    eta = F(1, 4)
    ell = b-a
    da, db, dt = q+qp*a, q+qp*b, q+qp*eta
    gap = ell/(da*db)
    N = cells.ceil(1/(2*gap))
    M = cells.floor(N/da)
    Q0, Q = 4*q+qp, q*s+qp*k
    ck(F(3, 16) < a < theta < b < eta, 'same_fixed_interior_tail_box')
    ck(ell == F(2*s+1, 16*s*s), 'exact_interval_width')
    ck(F(1, 40*k) < ell < F(1, 32*k), 'finite_gap_scale')
    ck(F(1, 2) <= N*gap < 1, 'literal_N_not_child_cutoff')
    ck(Q == k*Q0+q and gcd(k, s) == 1, 'primitive_physical_height')
    ck(db/da < F(11, 10), 'weight_distortion_below_eleven_tenths')
    ck(F(1, 40*k*dt*dt) < gap < F(1, 32*k*q*q), 'physical_gap_scale')
    first, left, right, steps = sb_first(a, b)
    ck(first == (k, s), 'first_separating_rational')
    ck(left == (k-1, s-4) and right == (1, 4), 'exact_farey_parents')
    ck(right[0]*left[1]-left[0]*right[1] == 1, 'unimodular_farey_bracket')
    # Exhaust all competitors whose physical height could be <=Q.
    for m in range(1, Q//q+1):
        for j in range(cells.ceil(m*a), cells.floor(m*b)+1):
            if q*m+qp*j > Q:
                continue
            u = right[0]*m-right[1]*j
            v = left[1]*j-left[0]*m
            ck(u >= 1 and v >= 1, 'positive_integer_farey_coordinates')
            ck(m == u*left[1]+v*right[1] and j == u*left[0]+v*right[0],
               'exact_farey_reconstruction')
            ck((j, m) == (k, s), 'unique_minimum_original_height')
    T = max(theta-a, b-theta)
    Kfirst = cells.ceil(1/(s*T))-1
    ck(T == F(1, 8*s) and Kfirst == 7, 'first_separator_low_split_seven')
    ck(Kfirst*s*T < 1 and Kfirst*db < N, 'first_split_active_at_literal_N')
    dfirst = q+qp*theta
    Jfirst = (da**-2+db**-2-2*dfirst**-2)/(2*qp*gap)
    ck(Jfirst < 0, 'first_separator_below_weighted_median')
    ck((db/da)**3/(2*s) < 1, 'asymmetric_width_proves_negative_coefficient')
    if k >= 2:
        ck(Kfirst//s == 0, 'selected_first_rational_has_no_harmonic')
    K = s-1
    T0 = eta-a
    ck(K*4*T0 < 1 and K*db < N, 'external_parent_low_split_active')
    ck(2*ell*K < F(1, 4), 'low_cutoff_from_original_N')
    beta = (1/da+1/db)/2
    Jt = (1-dt*beta)/qp
    A = sum((F(1, 4*j+3)-F(1, 4*j+1) for j in range(k)), F(0))/2
    H = cells.harmonic(k)
    ck(-F(1, 2) < A < 0, 'finite_residue_source_not_discarded')
    low = beta*A+2*K*Jt+beta*H/4
    ck(abs(beta*A+2*K*Jt) < F(1, q), 'combined_residue_and_drift_bound')
    high_bound = db/(4*ell*da*da*K)
    ck(F(1, 4)/ell/K <= F(25, 11), 'sharp_uniform_split_factor')
    ck(high_bound < F(5, 2*q), 'complete_high_integral_majorant')
    distortion = (beta-1/dt)*H/4
    ck(0 < distortion < F(1, 48*q), 'physical_parent_coefficient_distortion')
    ck(abs(low-H/Q0)+high_bound < F(4, q), 'full_four_over_q_certificate')
    for w in [a, theta, (a+b)/2, b]:
        ck(cells.rotation(w, K) == A+2*K*(w-eta)+H/4,
           'exact_external_parent_pointwise_profile')
    result = {'q': q, 'q0': qp, 'k': k, 's': s, 'Q': Q, 'Q0': Q0,
              'a': str(a), 'b': str(b), 'N': N, 'M': M,
              'Kfirst': Kfirst, 'Kparent': K, 'sb_steps': steps,
              'first_signed_coefficient': str(Jfirst/s),
              'Hk': str(H), 'parent_low_integral': str(low),
              'complete_high_bound': str(high_bound)}
    if integrate:
        parts = []
        for m in range(1, M+1):
            stop = min(b, F(N-q*m, qp*m))
            value = F(0) if stop <= a else cells.one_integral(a, stop, q, qp, m)
            parts.append(value/gap)
            if m <= K:
                ck(stop == b, 'every_parent_low_row_active')
            if stop > a:
                ck(m*(q+qp*stop) <= N, 'original_slanted_height_preserved')
        I = sum(parts, F(0))
        ck(sum(parts[:K], F(0)) == low, 'integrated_external_profile')
        high = sum(parts[K:], F(0))
        ck(abs(high) <= high_bound, 'joint_high_bound_actual_finite_sum')
        ck(abs(I-H/Q0) < F(4, q), 'full_literal_cutoff_parent_asymptotic_bound')
        result.update({'I': str(I), 'high': str(high), 'I_decimal': float(I)})
    return result


def physical_window():
    band_path = ROOT/'r611/native_child.json'
    band = json.loads(band_path.read_text())
    c = band['centers'][-1]
    q, qp = int(c['q']), int(c['qprev'])
    r = F(*map(int, c['r']))
    lo, hi = [F(*map(int, x)) for x in band['original_root_band']]
    tail = lambda x: 1/((1/(q*(x-r))-qp)/q)
    a0, b0 = tail(lo), tail(hi)
    ck(a0 < F(3, 16) < F(1, 4) < b0, 'whole_family_inside_unchanged_stage2828')
    s, theta, a, b = family(q)
    ck(s > q+qp*a, 'actual_chart_large_denominator_counterbranch')
    inp = ROOT/'r519/input.json'
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    ck(digest(inp) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_T0_input_unchanged')
    source = json.loads((ROOT/'r611/refined_source.json').read_text())
    ck(len(source['error_components']) == 14, 'all_fourteen_allowances_retained')
    return {'stage': c['stage'], 'band_sha256': digest(band_path),
            'input_sha256': digest(inp), 'q_digits': len(str(q)),
            'tail_box_enclosure': [float(a0), float(b0)],
            'whole_family_fits': True, 'allowance_keys': list(source['error_components']),
            'root_equations_satisfied_by_family': 'not established',
            'original_pair_excluded': False}


if __name__ == '__main__':
    records = [control_case(q, qp, k) for q, qp in [(1, 1), (2, 1), (2, 2),
                                                   (5, 1), (8, 5), (13, 8)]
               for k in [1, 2, 3, 4, 7, 12, 25]]
    # Larger exact finite coefficient certificates avoid enumerating the huge bank.
    large = [control_case(5, 3, k, integrate=False) for k in [50, 100, 250]]
    physical = physical_window()
    output = {'scope': 'finite supporting arithmetic, no Lean or root certificate',
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'reused_integrator_sha256': hashlib.sha256((ROOT/'r615/integrated_return.py').read_bytes()).hexdigest(),
              'integrated_cases': records, 'larger_coefficient_certificates': large,
              'physical': physical, 'assertions': dict(COUNT),
              'total_assertions': sum(COUNT.values()),
              'Lean_verification_claimed': False, 'verified_metric_delta': 0}
    (HERE/'farey_parent_resonance.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'integrated_cases': len(records), 'coefficient_cases': len(large),
                      'total_assertions': output['total_assertions'],
                      'Lean_verification_claimed': False}))
