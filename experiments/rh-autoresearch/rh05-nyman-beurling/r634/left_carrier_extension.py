"""Signed extension of the original K480 carrier and its complete consumer.

Requires Python >= 3.12 and python-flint 0.8.0. Install with the selected
interpreter's `python -m pip install python-flint==0.8.0` if necessary.
Finite directed arithmetic does not verify the infinite physical suppliers.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(ok, name):
    assert ok, name
    COUNT[name] += 1


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads((ROOT/p).read_text())


def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def st(x, digits=650):
    return x.str(digits, more=True)


def load(name, path):
    spec = spec_from_file_location(name, path)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r632/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'unchanged_original_input')
    ck(old['program_sha256'] == sha(ROOT/'r632/fixed_parent_acquisition.py'),
       'previous_source_producer_bound')
    ck((old['K_bits'], old['B_bits'], old['left'], old['h']) ==
       (480, 496, 29454, '1/90'), 'unchanged_previous_actual_grid')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'original_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))) and abs(aq) <= 1,
       'original_moving_coefficient')
    disc = load('r634_discrepancy', ROOT/'r563/denominator_discrepancy.py')
    pair = load('r634_paired', ROOT/'r630/recover_carrier.py')
    flat = load('r634_jets', ROOT/'r501/flattened_laplace.py')
    K, Mold = 2**480, 29454
    data = disc.budget(Q(A, S), K)
    C2, C3 = ab(data['C2']), ab(data['C3'])
    a, h, mu = ab(aq), arb(1)/90, arb(1)/(6*arb(S)**2)

    def left(M):
        T = (-M*h).exp()
        return mu*T/2+C2*T*T/(2*arb(1).exp())+abs(a)*C3*T**3/18

    M = Mold
    while not left(M) < arb('1e-287'):
        M += 1
    ck(M == 29845 and left(M) < arb('1e-287') < left(M-1),
       'minimal_complete_left_target')
    ck(left(Mold).overlaps(arb(old['error_components']['left'])),
       'old_complete_left_reconstructed')
    ev = pair.Paired(A, S, K+1, a)
    jet = flat.Evaluator(K+1, A, S)
    total, rows = arb(0), []
    for j in range(-M, -Mold):
        t = (j*h).exp()
        value = ev.value(t)*t**3/2
        ck(value.is_finite() and value.rad() < arb('1e-500'),
           'actual_signed_original_node')
        encoded = st(value)
        ck(arb(encoded).contains(value), 'outward_node_serialization')
        rows.append({'j': j, 'value': encoded})
        total += value
        if j in (-M, (-M-Mold-1)//2, -Mold-1):
            independent = flat.extract(jet.flattened(t), a)*t**3/2
            ck(independent.overlaps(value) and abs(independent-value) < arb('1e-450'),
               'independent_seven_jet_native_node')
    correction = h*total
    ck(len(rows) == M-Mold and len({r['j'] for r in rows}) == len(rows),
       'contiguous_new_grid_no_overlap')
    ck(rows[0]['j'] == -M and rows[-1]['j'] == -Mold-1,
       'all_new_nodes_strictly_left_of_previous')
    ck(arb(st(correction)).contains(correction), 'outward_correction_serialization')
    errors = dict(old['error_components'])
    ck(len(errors) == 15 and all(arb(v)>0 for v in errors.values()),
       'all_fifteen_old_debit_obligations')
    errors['left'] = st(left(M), 180)
    for key, value in old['error_components'].items():
        if key != 'left':
            ck(errors[key] == value, 'every_other_debit_byte_exact')
    finite = arb(old['finite_grid'])+correction
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete),
       'new_complete_source_inside_previous_complete_source')
    ck(finite.rad() < arb('1e-289'), 'inherited_finite_radius_kept')
    out = {
        'scope': 'finite same-phase carrier; infinite physical realization remains conditional',
        'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
        'previous_source_sha256': sha(ROOT/'r632/refined_source.json'),
        'dependency_sha256': {p: sha(ROOT/p) for p in [
            'r563/denominator_discrepancy.py', 'r630/recover_carrier.py',
            'r501/flattened_laplace.py', 'r501/review/scalar_flatten.py']},
        'bits': 3072, 'K_bits': 480, 'B_bits': 496,
        'old_left': Mold, 'left': M, 'right': old['right'], 'h': '1/90',
        'strip_half_width': old['strip_half_width'],
        'first_j': -M, 'last_j': -Mold-1, 'nodes': len(rows), 'selected_nodes': rows,
        'correction': st(correction), 'correction_radius': st(correction.rad(), 100),
        'finite_grid': st(finite), 'raw_finite_radius': st(finite.rad(), 100),
        'complete_source': st(complete),
        'serialized_complete_radius': st(arb(st(complete)).rad(), 100),
        'error_components': errors, 'analytic_radius': st(analytic, 180),
        'left_target': '1e-287', 'left_at_previous_node': st(left(M-1), 180),
        'source_prefix_budget_bits': old['source_prefix_budget_bits'],
        'source_interval_prefix_factor': old['source_interval_prefix_factor'],
        'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
        'source_floor_phase_changed': False, 'fixed_T0_changed': False,
        'literal_N_changed': False, 'all_fifteen_debits_retained': True,
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
        'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values()),
        'seconds': time.perf_counter()-start,
    }
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ['nodes', 'left', 'correction',
          'analytic_radius', 'total_assertions', 'seconds']}, indent=2), flush=True)
    return out


def consume(src):
    ctx.prec = 60000
    inp, sm, native, phy = [read(p) for p in [
        'r519/input.json', 'r519/smooth.json', 'r611/native_child.json',
        'r558/joint_supplier.json']]
    c = native['centers'][-1]
    q, q0 = int(c['q']), int(c['qprev'])
    U0 = int(Q(*map(int, c['r']))*q)
    U1 = (U0*q0+1)//q
    B, P = 5*q+q0, 5*U0+U1
    D7, P7 = 34*q+7*q0, 34*U0+7*U1
    D2, P2 = 73*q+15*q0, 73*U0+15*U1
    D, p = 467*q+96*q0, 467*U0+96*U1
    inv = 180*q+37*q0
    parent, alpha, theta = Q(p, D), Q(P, B), Q(q, B)
    ck(U1*q-U0*q0 == 1 and P2*D7-P7*D2 == -1,
       'unchanged_full_physical_chart_reversed_orientation')
    ck(D == 5*D2+3*D7 and p == 5*P2+3*P7 and inv == 2*D2+D7,
       'actual_parent_full_physical_coordinates')
    ck(parent == (U0+U1*Q(96, 467))/(q+q0*Q(96, 467)),
       'actual_X_96_over_467')
    ck(p*inv % D == 1, 'actual_physical_modular_inverse')
    physical_digits = len(str(D))
    original_digits = len(str(((1000*parent+1)/(2001*parent+2)).denominator))
    ck((physical_digits, original_digits) == (1458, 4093),
       'full_physical_and_original_H_denominators')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_smooth_floor')
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))

    def level(x):
        d = ab(x-yc)
        dist = abs(d)
        transport = dist*(arb(31)/2-dist.log())
        coord = arb(sm['original_window_coordinate'])+Y*d
        ck(-1 < coord < 1, 'same_original_physical_window')
        return smooth-source+Y*d+arb(0, green)+arb(0, transport.upper()), transport

    value, transport = level(parent)
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kp = -2*arb(D).log()+cc+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta < arb(1)/4 and Up+Kp > 1, 'original_two_root_straddle_domain')
    ck(window > arb('1.66404196805348e4089'), 'same_parent_straddle_window')
    separated = not value.contains(0)
    negative_log = -(-value).log() if value < 0 else None
    excludes_straddle = bool(value > 0 or
                             (negative_log is not None and negative_log < window))
    fa, _ = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    w = lambda t: (arb(B)+q*t)/(5*arb(B)-q0*t)
    blo, bhi = ab(theta)+1/thi, ab(theta)+1/tlo
    vlo, vhi = 1/(bhi-7), 1/(blo-7)
    Wlo, Whi = 1/(vhi-2), 1/(vlo-2)
    ck(tlo > 0 and 7 < blo < bhi < 8 and 2 < vlo < vhi < 3,
       'preserved_previous_reciprocal_cells')
    prior = read('r632/fixed_parent_level.json')['native_w_strip']
    ck(w(tlo) > arb(prior[0]) and w(thi) < arb(prior[1]),
       'complete_native_band_strictly_nested')
    if separated:
        ck(excludes_straddle, 'actual_level_outside_zero_and_straddle_window')
        if value > 0:
            ck(Wlo > arb(5)/3, 'native_band_selects_W_greater_than_parent')
        else:
            ck(Whi < arb(5)/3, 'native_band_selects_W_less_than_parent')
    out = {
        'scope': 'conditional same-T0 parent separation and native localization only',
        'program_sha256': sha(Path(__file__)), 'source_sha256': sha(HERE/'refined_source.json'),
        'supplier_sha256': {p: sha(ROOT/p) for p in [
            'r519/input.json', 'r519/smooth.json', 'r611/native_child.json',
            'r558/joint_supplier.json', 'r633/coupled_return.json']},
        'parent': [str(p), str(D)], 'physical_denominator_digits': physical_digits,
        'original_H_denominator_digits': original_digits,
        'same_fixed_T0_level': st(value, 180),
        'level_bounds': [st(value.lower(), 180), st(value.upper(), 180)],
        'sign': 'negative' if value < 0 else 'positive' if value > 0 else 'unresolved',
        'transport_allowance': st(transport, 100), 'complete_Green_allowance': st(green, 100),
        'parent_straddle_log_window_lower': st(window.lower(), 100),
        'actual_negative_log_inverse_upper': st(negative_log.upper(), 100) if negative_log is not None else None,
        'same_alpha_level': st(fa, 180), 'native_error_2E2': st(2*E2, 100),
        'native_t_strip': [st(tlo.lower(), 100), st(thi.upper(), 100)],
        'native_w_strip': [st(w(tlo).lower(), 100), st(w(thi).upper(), 100)],
        'reciprocal_beta_strip': [st(blo.lower(), 100), st(bhi.upper(), 100)],
        'v_strip': [st(vlo.lower(), 100), st(vhi.upper(), 100)],
        'W_strip': [st(Wlo.lower(), 100), st(Whi.upper(), 100)],
        'literal_N_changed': False, 'fixed_T0_changed': False,
        'parent_endpoint_roots_conditionally_excluded': separated,
        'parent_strict_straddles_conditionally_excluded': excludes_straddle,
        'same_side_pairs_unresolved': True, 'original_pair_excluded': False,
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
        'verified_metric_delta': 0, 'assertions': dict(COUNT),
        'total_assertions': sum(COUNT.values()),
    }
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ['sign', 'level_bounds', 'W_strip',
          'total_assertions']}, indent=2), flush=True)


if __name__ == '__main__':
    consume(acquire())
