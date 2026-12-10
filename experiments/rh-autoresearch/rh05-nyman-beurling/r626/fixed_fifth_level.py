"""Recover finite source tails and enclose the unchanged fifth-parent level.

Requires Python >=3.12 and python-flint. Infinite reconstruction, discrepancy
and whole-window smooth bounds remain conditional analytic suppliers.
"""
from collections import Counter
from fractions import Fraction as Rat
from functools import cache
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
HISTORY = [
    ('omitted_r588_cutoff_increment', 400, 408, -24533),
    ('omitted_new_cutoff_increment', 408, 416, -25043),
    ('omitted_r593_cutoff_increment', 416, 424, -25553),
    ('omitted_r596_cutoff_increment', 424, 432, -26065),
    ('omitted_r602_cutoff_increment', 432, 440, -26580),
    ('omitted_r605_cutoff_increment', 440, 448, -27098),
    ('omitted_r606_cutoff_increment', 448, 456, -27622),
    ('omitted_r608_cutoff_increment', 456, 464, -28155),
    ('omitted_r611_cutoff_increment', 464, 472, -28714),
]


def ck(value, key):
    assert value, key
    COUNT[key] += 1


def read(name):
    return json.loads((ROOT/name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ab(value):
    value = Rat(value)
    return arb(value.numerator)/value.denominator


def st(value, digits=650):
    return value.str(digits, more=True)


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r619/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'unchanged_original_input')
    ck(old['program_sha256'] == sha(ROOT/'r619/fixed_parent_level.py'),
       'previous_producer_binding')
    ck((old['K_bits'], old['B_bits'], old['left'], old['right'], old['h'])
       == (472, 488, 29154, 584, '1/90'), 'unchanged_frequency_and_right_grid')
    ck(old['evaluator_sha256'] == sha(ROOT/'r501/flattened_laplace.py')
       and old['discrepancy_sha256'] == sha(ROOT/'r563/denominator_discrepancy.py'),
       'reused_exact_evaluator_and_discrepancy_binding')
    # Historical endpoints are the last actually acquired frequency differences.
    previous = read('r609/refined_source.json')
    for key, ob, nb, end in HISTORY[:-1]:
        rows = [r['j'] for r in previous['selected_nodes']
                if r['stage'] == {'omitted_r588_cutoff_increment': 'recover_r588',
                    'omitted_new_cutoff_increment': 'recover_r590'}.get(
                        key, 'recover_'+key.split('_')[1])]
        ck(rows and max(rows) == end, 'historical_last_acquired_index')
        ck(old['error_components'][key] == previous['error_components'][key],
           'historical_debit_unchanged_since_acquisition')
    last = read('r611/refined_source.json')
    ck(max(r['j'] for r in last['selected_nodes'] if r['stage'] == 'new_cutoff')
       == HISTORY[-1][3], 'latest_last_acquired_index')
    A, S = int(inp['A']), int(inp['S'])
    yc = Rat(int(inp['y_num']), int(inp['y_den']))
    aq = Rat(int(inp['a_num']), int(inp['a_den']))
    ck(Rat(yc.numerator % yc.denominator, yc.denominator) == Rat(A, S),
       'literal_original_phase')
    ck(aq == -2*(1/(yc+Rat(1, 1000))+1/(yc+Rat(2, 2001))),
       'literal_moving_coefficient')
    h, a = arb(1)/90, ab(aq)
    flat = load('r626_evaluator', ROOT/'r501/flattened_laplace.py')
    disc = load('r626_discrepancy', ROOT/'r563/denominator_discrepancy.py')

    @cache
    def budget(bits):
        return disc.budget(Rat(A, S), 2**bits)

    mu = arb(1)/(6*arb(S)**2)

    def left(M):
        t, data = (-M*h).exp(), budget(472)
        return (mu*t/2+ab(data['C2'])*t*t/(2*arb(1).exp())
                +abs(a)*ab(data['C3'])*t**3/18)

    def tail(J, ob, nb):
        t, data, n0 = (J*h).exp(), budget(nb), arb(2**ob+1)
        ck(n0*t > 3, 'monotone_complete_Abel_envelope_domain')
        return ((ab(data['C2'])+abs(a)*ab(data['C3'])/(3*n0))
                *(-n0*t).exp()*(t*t+2*t/n0+2/n0**2))

    ck(left(29154).overlaps(arb(old['error_components']['left'])),
       'previous_left_debit_recomputed')
    errors = dict(old['error_components'])
    errors['left'] = st(left(29354), 180)
    for key, ob, nb, end in HISTORY:
        ck(tail(end, ob, nb).overlaps(arb(errors[key])),
           'previous_historical_Abel_debit_recomputed')
        errors[key] = st(tail(end+8, ob, nb), 180)
        ck(arb(errors[key]) < arb('4e-282'), 'recovered_historical_tail_target')
    targeted = {'left'} | {r[0] for r in HISTORY}
    for key, value in old['error_components'].items():
        if key not in targeted:
            ck(errors[key] == value, 'untargeted_debit_preserved_verbatim')
    ck(len(errors) == 14, 'fourteen_analytic_allowances_retained')
    predicted = arb(old['finite_grid']).rad()+sum(
        (arb(v).upper() for v in errors.values()), arb(0))+arb('1e-300')
    ck(predicted < arb('2.1e-281'), 'complete_radius_before_new_node_values')
    # Success requires the actual signed interval, rather than this forecast.
    stages = [('left', None, 472, -29354, -29155)]
    stages += [(key, ob, nb, end+1, end+8) for key, ob, nb, end in HISTORY]
    evaluators = {b: flat.Evaluator(2**b+1, A, S) for b in range(400, 473, 8)}
    rows, parts = [], {}
    for name, ob, nb, first, final in stages:
        subtotal = arb(0)
        for j in range(first, final+1):
            t = (j*h).exp()
            value = flat.extract(evaluators[nb].flattened(t), a)
            if ob is not None:
                value -= flat.extract(evaluators[ob].flattened(t), a)
            value *= t**3/2
            ck(value.is_finite() and value.rad() < arb('1e-300'),
               'acquired_node_finite_radius')
            row = {'stage': name, 'old_bits': ob, 'new_bits': nb,
                   'j': j, 'value': st(value)}
            ck(arb(row['value']).contains(value), 'outward_node_serialization')
            rows.append(row)
            subtotal += value
        parts[name] = st(h*subtotal)
        ck((h*subtotal).rad() < arb('1e-300'), 'weighted_component_radius')
        print(json.dumps({'stage': name, 'nodes': final-first+1,
                          'seconds': time.perf_counter()-start}), flush=True)
    ck(len(rows) == 272 and len({(r['stage'], r['j']) for r in rows}) == 272,
       'all_272_nodes_once')
    correction = sum((arb(v) for v in parts.values()), arb(0))
    finite = arb(old['finite_grid'])+correction
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'nested_complete_source')
    ck(complete.rad() < arb('2.1e-281'), 'actual_complete_radius')
    result = {
        'scope': 'conditional original source; directed finite acquisition only',
        'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
        'old_source_sha256': sha(ROOT/'r619/refined_source.json'),
        'evaluator_sha256': sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_sha256': sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits': 3072, 'K_bits': 472, 'B_bits': 488, 'left': 29354,
        'right': 584, 'h': '1/90', 'strip_half_width': '3*pi/8',
        'new_node_count': len(rows), 'selected_nodes': rows, 'parts': parts,
        'correction': st(correction), 'finite_grid': st(finite),
        'raw_finite_radius': st(finite.rad(), 180), 'error_components': errors,
        'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
        'complete_radius': st(complete.rad(), 180),
        'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
    }
    ck(arb(result['finite_grid']).contains(finite)
       and arb(result['complete_source']).contains(complete),
       'outward_complete_serialization')
    (HERE/'refined_source.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


def separate(source):
    ctx.prec = 60000
    inp, sm = read('r519/input.json'), read('r519/smooth.json')
    native, phy = read('r611/native_child.json'), read('r558/joint_supplier.json')
    center = native['centers'][-1]
    ck((center['stage'], center['epsilon']) == (2828, 1), 'unchanged_even_chart')
    q, q0 = int(center['q']), int(center['qprev'])
    u0 = int(Rat(*map(int, center['r']))*q)
    u1 = (u0*q0+1)//q
    ck(u1*q-u0*q0 == 1, 'literal_unimodular_chart')
    P, B, Q = 5*u0+u1, 5*q+q0, 4*q+q0
    alpha, xi = Rat(P, B), Rat(4*u0+u1, Q)
    ck(alpha.denominator == B and (P*q) % B == 1, 'full_physical_parent_inverse')
    ck(xi-alpha == Rat(1, Q*B), 'exact_parent_displacement')
    original = Rat(1000*P+B, 2001*P+2*B)
    ck(original.denominator == 2001*P+2*B
       and len(str(original.denominator)) == 4091, 'original_H_denominator_preserved')
    yc = Rat(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**sm['smooth_floor_places']
    ck(sm['smooth_floor_places'] == 4037, 'smooth_floor_places_retained')
    smooth = (arb(2*int(sm['smooth_floor'])+1)/(2*scale)
              +arb(0, (1/(2*scale)).upper()))
    green = max(arb(sm['complete_Green_error']).upper(), sum(
        (arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    full_source = (arb(source['finite_grid'])+arb(0, analytic.upper())).union(
        arb(source['complete_source']))
    displacement = ab(alpha-yc)
    d = abs(displacement)
    transport = d*(arb(31)/2-d.log())
    mismatch = (smooth-full_source+arb(0, green)+Y*displacement
                +arb(0, transport.upper()))
    ck(arb(sm['original_window_coordinate'])+Y*displacement < 1
       and arb(sm['original_window_coordinate'])+Y*displacement > -1,
       'alpha_in_original_physical_window')
    ck(mismatch < arb('-2e-281') and mismatch > arb('-7e-281'),
       'actual_fifth_level_separated_from_zero')
    eps, logB = 5/Y, arb(B).log()
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    U = arb(B)*(Y-2-eps-logB)+2*logB-c-1
    K = -2*logB+c+arb(2).log()+B*eps+1
    # Compare logarithms; no exp(-U) or tiny physical gap is rounded to zero.
    tiny_level_log = U+(2*arb(B)).log()-(U+K).log()
    actual_log = (-mismatch).log()
    ck(tiny_level_log > arb('1.77557081634494e4087')
       and -actual_log < arb(650), 'actual_level_outside_straddle_necessary_window')
    oldlo = arb(read('r624/absolute_level_envelope.json')['rational_parents']['1/5']['lower'])
    oldhi = arb(read('r624/absolute_level_envelope.json')['rational_parents']['1/5']['upper'])
    ck(mismatch > oldlo and mismatch < oldhi, 'new_level_inside_previous_enclosure')
    # Recenter the complete native affine envelope at alpha. Two bounded
    # correlated source residuals cost 2*E2; no monotonicity of F is used.
    E2 = (2*(2+arb(Q).log()+eps)/arb(Q)**2
          +8/arb(Q)**3+2/arb(Q)**4)
    oldenv = read('r624/absolute_level_envelope.json')
    ck(E2.overlaps(arb(oldenv['signed_uniform_error_E2'])),
       'complete_native_envelope_recomputed')
    ck(mismatch.upper()+2*E2 < 0, 'entire_native_digit_five_branch_negative')
    A0 = Y/arb(Q)**2
    salpha = arb(Q)/B
    slo = salpha+(mismatch.lower()-2*E2)/A0
    shi = salpha+(mismatch.upper()+2*E2)/A0
    W = lambda s: (Q-s*q)/(4*Q+s*q0)
    wlo, whi = W(shi), W(slo)
    ck(wlo > ab(Rat(1, 5)) and whi < ab(Rat(1, 4)),
       'every_native_root_is_in_digit_four')
    ck(wlo > arb('0.203') and whi < arb('0.212'),
       'outward_terminal_root_strip')
    # Recompute the original native geometry used by the uniform |s|<=2 bound.
    for pair in native['original_root_band']:
        endpoint = Rat(*map(int, pair))
        scaled = ab(Q*Q*(xi-endpoint))
        ck(abs(scaled) < 2, 'full_native_envelope_domain')
        coord = arb(sm['original_window_coordinate'])+Y*ab(endpoint-yc)
        ck(-1 < coord < 1, 'complete_native_segment_in_Wphys')
    # Literal cutoff control is a property of the unchanged actual gap.
    for n in range(2, 32):
        delta = Rat(1, n**4)
        N = (delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
        ck(Rat(1, 2) <= N*delta < 1, 'literal_N_regression_control')
    return {
        'scope': 'conditional fixed-T0 separation; not general-pair exclusion or Lean proof',
        'input_sha256': FIXED,
        'supplier_sha256': {name: sha(ROOT/name) for name in [
            'r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
            'r611/native_child.json', 'r619/refined_source.json']},
        'source_sha256': sha(HERE/'refined_source.json'),
        'program_sha256': sha(Path(__file__)),
        'alpha': [str(P), str(B)], 'B_digits': len(str(B)),
        'original_H_denominator_digits': len(str(original.denominator)),
        'actual_fifth_parent_level': st(mismatch, 180),
        'level_bounds': [st(mismatch.lower(), 180), st(mismatch.upper(), 180)],
        'level_log_inverse_upper': st(-actual_log.lower(), 180),
        'necessary_straddle_level_log_inverse_lower': st(tiny_level_log, 100),
        'transport_error': st(transport, 100), 'green_error': st(green, 100),
        'recentered_native_error': st(2*E2, 100),
        'necessary_terminal_root_strip': [st(wlo.lower(), 100), st(whi.upper(), 100)],
        'native_digit_five_conditionally_excluded': True,
        'remaining_native_digit': 4,
        'strict_straddle_conditionally_excluded': True,
        'either_endpoint_equals_alpha_conditionally_excluded': True,
        'same_side_cases_unresolved': True, 'root_uniqueness_proved': False,
        'original_pair_excluded': False, 'original_T0_changed': False,
        'literal_N_changed': False, 'all_fourteen_allowances_retained': True,
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
        'verified_metric_delta': 0,
    }


if __name__ == '__main__':
    result = separate(acquire())
    result.update(assertions=dict(COUNT), total_assertions=sum(COUNT.values()))
    (HERE/'fixed_fifth_level.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in [
        'level_bounds', 'necessary_straddle_level_log_inverse_lower',
        'strict_straddle_conditionally_excluded', 'total_assertions']}, indent=2))
