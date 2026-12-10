"""Acquire four original right nodes and compare the same fixed-T0 level.

Python >=3.12 and python-flint. Infinite physical reconstruction, transport,
and smooth suppliers remain conditional; no Lean acceptance is asserted.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((ROOT/name).read_text())


def ab(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def st(value, digits=180):
    return value.str(digits, more=True)


def right(R):
    t = (arb(R)/90).exp()
    return 5*(-t).exp()*(t*t+2*t+2)/(48*(1-(-t).exp())**2)


def acquire():
    ctx.prec = 4096
    old, inp = read('r626/refined_source.json'), read('r519/input.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'literal_original_source_input')
    ck(old['program_sha256'] == sha(ROOT/'r626/fixed_fifth_level.py'),
       'previous_source_producer_binding')
    ck((old['K_bits'], old['B_bits'], old['left'], old['right'], old['h'])
       == (472, 488, 29354, 584, '1/90'), 'original_grid_except_right_endpoint')
    evaluator_path = ROOT/'r501/flattened_laplace.py'
    ck(old['evaluator_sha256'] == sha(evaluator_path), 'pinned_flattened_evaluator')
    spec = spec_from_file_location('r629_flattened', evaluator_path)
    flat = module_from_spec(spec)
    spec.loader.exec_module(flat)
    A, S = int(inp['A']), int(inp['S'])
    yc = F(int(inp['y_num']), int(inp['y_den']))
    aq = F(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == F(A, S), 'original_phase_not_rational_parent_phase')
    ck(aq == -2*(1/(yc+F(1, 1000))+1/(yc+F(2, 2001))) and abs(aq) < 1,
       'original_moving_coefficient_and_right_envelope_domain')
    h, a = arb(1)/90, ab(aq)
    evaluator = flat.Evaluator(2**472+1, A, S)
    rows, total = [], arb(0)
    for j in range(585, 589):
        t = (j*h).exp()
        value = flat.extract(evaluator.flattened(t), a)*t**3/2
        ck(value.is_finite() and value.rad() < arb('1e-500'),
           'directed_original_right_node')
        encoded = st(value, 650)
        ck(arb(encoded).contains(value), 'outward_new_node_serialization')
        rows.append({'j': j, 'value': encoded})
        total += value
    correction = h*total
    errors = dict(old['error_components'])
    ck(right(584).overlaps(arb(errors['right'])), 'old_complete_right_bound_recomputed')
    errors['right'] = st(right(588))
    for key, value in old['error_components'].items():
        if key != 'right':
            ck(errors[key] == value, 'every_untargeted_analytic_debit_verbatim')
        ck(arb(errors[key]) > 0, 'all_fourteen_nonzero_analytic_debits')
    ck(len(errors) == 14 and arb(errors['right']) < arb('2e-294'),
       'complete_right_tail_reduced_with_all_debits_present')
    finite = arb(old['finite_grid'])+correction
    analytic = sum((arb(x).upper() for x in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(finite.rad() >= arb(old['raw_finite_radius']), 'carrier_radius_not_removed')
    ck(arb(old['complete_source']).contains(complete), 'complete_source_nested')
    result = {'scope': 'directed finite acquisition; infinite realization conditional',
              'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
              'old_source_sha256': sha(ROOT/'r626/refined_source.json'),
              'evaluator_sha256': sha(evaluator_path),
              'K_bits': 472, 'B_bits': 488, 'left': 29354, 'right': 588,
              'h': '1/90', 'strip_half_width': '3*pi/8',
              'selected_nodes': rows, 'new_node_count': 4,
              'correction': st(correction, 650), 'finite_grid': st(finite, 650),
              'error_components': errors, 'analytic_radius': st(analytic),
              'complete_source': st(complete, 650), 'complete_radius': st(complete.rad()),
              'raw_finite_radius': st(finite.rad()),
              'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
              'physical_realization_verified': False, 'Lean_acceptance_claimed': False}
    ck(arb(result['complete_source']).contains(complete), 'complete_source_serialization')
    (HERE/'refined_source.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


def separate(source):
    ctx.prec = 60000
    inp, sm = read('r519/input.json'), read('r519/smooth.json')
    native, phy = read('r611/native_child.json'), read('r558/joint_supplier.json')
    old_level = read('r626/fixed_fifth_level.json')
    for name, digest in old_level['supplier_sha256'].items():
        ck(sha(ROOT/name) == digest, 'unchanged_original_physical_supplier')
    center = native['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    u0 = int(F(*map(int, center['r']))*q)
    u1 = (u0*q0+1)//q
    B, P, Q = 5*q+q0, 5*u0+u1, 4*q+q0
    D, p = 24*q+5*q0, 24*u0+5*u1
    x5, alpha, theta = F(p, D), F(P, B), F(q, B)
    tk = F(B, D)
    ck(u1*q-u0*q0 == 1 and D == 5*B-q, 'original_unimodular_integer_parent')
    ck(x5 == alpha+tk/(B*B) and theta+1/tk == 5 and x5.denominator == D,
       'literal_physical_cusp_and_reciprocal_integer')
    original = (1000*x5+1)/(2001*x5+2)
    ck(len(str(original.denominator)) == 4092, 'full_original_H_denominator')
    yc = F(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'complete_smooth_floor')
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    full_source = (arb(source['finite_grid'])+arb(0, analytic.upper())).union(
        arb(source['complete_source']))

    def level(x):
        disp = ab(x-yc)
        d = abs(disp)
        transport = d*(arb(31)/2-d.log())
        coord = arb(sm['original_window_coordinate'])+Y*disp
        ck(-1 < coord < 1, 'same_original_physical_window')
        return (smooth-full_source+arb(0, green)+Y*disp+arb(0, transport.upper()),
                transport)

    f5, transport = level(x5)
    fa, _ = level(alpha)
    E2 = 2*(2+arb(Q).log()+5/Y)/arb(Q)**2+8/arb(Q)**3+2/arb(Q)**4
    ck(f5 > arb('5e-282') and f5 < arb('2.7e-281'), 'actual_fixed_T0_x5_positive')
    ck(f5.lower() > 2*E2, 'complete_native_right_subinterval_exclusion')
    ck(arb(old_level['actual_fifth_parent_level']).contains(fa),
       'new_alpha_level_nested_in_previous')
    ck((fa+Y/arb(B)**2*ab(tk)+arb(0, (2*E2).upper())).contains(f5),
       'same_level_affine_crosscheck')
    lam0 = B*(Y-2-arb(B).log())
    log_window = (lam0-2)/ab(tk)+3*arb(B).log()-3*ab(tk).log()
    ck(log_window > arb('8.56626934605039e4087'), 'unchanged_straddle_window')
    # A root satisfies 0=F(alpha)+Y*t/B^2+epsilon, |epsilon|<=2E2.
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    w = lambda t: (arb(B)+q*t)/(5*arb(B)-q0*t)
    wlo, whi = w(tlo), w(thi)
    beta_lo, beta_hi = ab(theta)+1/thi, ab(theta)+1/tlo
    ck(tlo > 0 and thi < ab(tk), 'every_native_root_strictly_left_of_x5')
    ck(beta_lo > 5 and beta_hi < 9 and whi < ab(F(5, 24)),
       'remaining_integer_parents_and_same_cells_retained')
    for k in [6, 7, 8]:
        tk_other = ab(F(B, k*B-q))
        ck(tlo < tk_other and tk_other < thi,
           'remaining_integer_parent_inside_actual_root_enclosure')
    ck(wlo > arb('0.20477579944194042659')
       and whi < arb('0.20765963269258296855')
       and beta_lo > arb('5.42218252563639')
       and beta_hi < arb('8.57556109427993'), 'outward_published_root_strip')
    result = {'scope': 'conditional same-fixed-T0 level; not general-pair exclusion',
              'program_sha256': sha(Path(__file__)),
              'source_sha256': sha(HERE/'refined_source.json'),
              'previous_return_sha256': sha(ROOT/'r628/integer_cell_return.json'),
              'supplier_sha256': {name: sha(ROOT/name) for name in [
                  'r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
                  'r611/native_child.json', 'r626/refined_source.json']},
              'x5': [str(p), str(D)], 'x5_physical_denominator_digits': len(str(D)),
              'original_H_denominator_digits': len(str(original.denominator)),
              'same_fixed_T0_level': st(f5),
              'level_bounds': [st(f5.lower()), st(f5.upper())],
              'same_alpha_level': st(fa), 'transport_error': st(transport),
              'complete_Green_allowance': st(green), 'native_error_2E2': st(2*E2),
              'normalized_root_strip': [st(tlo.lower()), st(thi.upper())],
              'native_w_strip': [st(wlo.lower()), st(whi.upper())],
              'reciprocal_beta_strip': [st(beta_lo.lower()), st(beta_hi.upper())],
              'unchanged_straddle_log_window_lower': st(log_window.lower(), 100),
              'x5_strict_straddles_conditionally_excluded': True,
              'x5_endpoint_roots_conditionally_excluded': True,
              'native_right_subinterval_conditionally_excluded': True,
              'remaining_integer_parent_candidates': [6, 7, 8],
              'integer_parents_excluded_by_native_strip': [5, 9, 10, 11],
              'remaining_open_integer_cells': [5, 6, 7, 8],
              'same_cell_cases_unresolved': True, 'other_integer_parents_unresolved': True,
              'root_uniqueness_proved': False, 'original_pair_excluded': False,
              'literal_N_changed': False, 'fixed_T0_changed': False,
              'all_fourteen_allowances_retained': True,
              'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
              'verified_metric_delta': 0}
    return result


if __name__ == '__main__':
    result = separate(acquire())
    result.update(assertions=dict(COUNT), total_assertions=sum(COUNT.values()))
    (HERE/'fixed_integer_level.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in [
        'level_bounds', 'native_w_strip', 'reciprocal_beta_strip', 'total_assertions']}, indent=2))
