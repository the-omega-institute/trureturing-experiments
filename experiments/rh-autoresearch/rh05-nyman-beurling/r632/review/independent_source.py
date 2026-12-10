"""Independent controls for the complete K472-to-K480 acquisition.

The actual infinite physical/source suppliers remain assumptions. Finite
controls below do not establish original-root existence or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import math
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()


def ck(ok, label):
    assert ok, label
    COUNT[label] += 1


def read(p):
    return json.loads((ROOT/p).read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def st(x):
    return x.str(140, more=True)


def bern(q, order):
    x = q-math.floor(q)
    return x*x-x+Q(1, 6) if order == 2 else x**3-Q(3, 2)*x*x+x/2


def ceil_dyadic(q):
    scale = 2**160
    return Q((q.numerator*scale+q.denominator-1)//q.denominator, scale)


@cache
def budget(x, length):
    """Independent exact implementation of the retained prefix allowance."""
    assert 1 <= length < x.denominator
    digits, denoms = [], [1]
    a, s, previous, current = x.numerator, x.denominator, 0, 1
    while a:
        digit, rem = divmod(s, a)
        digits.append(digit)
        previous, current = current, digit*current+previous
        denoms.append(current)
        a, s = rem, a
    stop = next(i for i, q in enumerate(denoms) if q > length)
    c2 = ceil_dyadic(Q(length, 6*x.denominator**2))
    c3 = Q(0)
    for i in range(stop):
        q, following = denoms[i:i+2]
        copies = min(digits[i]-(i == 0), length//q)
        deviation = Q(q*q//4, q*following)
        c2 += copies*ceil_dyadic(Q(1, 6*q)+deviation)
        c3 += copies*ceil_dyadic(Q(1, 8*q*q)+deviation/2)
    return c2, c3


def exact_controls():
    ctx.prec = 1024
    p = ROOT/'r501/review/scalar_flatten.py'
    spec = spec_from_file_location('r632_independent_scalar', p)
    scalar = module_from_spec(spec)
    spec.loader.exec_module(scalar)
    for den in range(3, 14):
        for num in (1, den//2):
            if math.gcd(num, den) != 1:
                continue
            phase = Q(num, den)
            for old, new in ((3, 8), (7, 17)):
                for aq in (Q(-1), Q(-1, 7)):
                    t = arb(3)/7
                    direct = sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                                 -ab(aq)*ab(bern(n*phase, 3))/3)
                                  for n in range(old+1, new+1)), arb(0))
                    function = lambda count: scalar.scalar(
                        num, den, count+1, ab(aq),
                        lambda c: (-c*t).exp(), arb,
                        lambda c: (-c*t).expm1())
                    ck((function(new)-function(old)).overlaps(direct),
                       'independent_scalar_matches_literal_finite_difference')
    for den in range(4, 24):
        for num in (1, den//2, den-1):
            if math.gcd(num, den) != 1:
                continue
            phase, mu = Q(num, den), Q(1, 6*den*den)
            old, new = max(1, den//4), den-1
            c2, c3 = budget(phase, new)
            for k in range(old+1, new+1):
                centered = sum((bern(n*phase, 2)-mu for n in range(1, k+1)), Q(0))
                ck(abs(centered) <= c2, 'centered_prefix_bound_test')
                block2 = sum((bern(n*phase, 2) for n in range(old+1, k+1)), Q(0))
                block3 = sum((bern(n*phase, 3) for n in range(old+1, k+1)), Q(0))
                ck(abs(block2) <= 2*c2+mu*(new-old),
                   'raw_range_partial_sum_keeps_mean_and_factor_two')
                ck(abs(block3) <= 2*c3, 'B3_range_partial_sum_factor_two')
            h = arb(1)/3
            J = 3
            n0 = arb(old+1)
            T = (J*h).exp()
            ck(n0*T > 3, 'complete_grid_tail_monotone_domain')
            for aq in (Q(-1), Q(-1, 7)):
                tail = (ab(c2)+ab(mu*(new-old))/2
                        +abs(ab(aq))*ab(c3)/(3*n0))*(-n0*T).exp()*\
                       (T*T+2*T/n0+2/n0**2)
                partial = arb(0)
                for j in range(J+1, J+35):
                    t = (j*h).exp()
                    term = sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                               -ab(aq)*ab(bern(n*phase, 3))/3)
                                for n in range(old+1, new+1)), arb(0))
                    partial += h*t**3*term/2
                ck(abs(partial) < tail, 'safe_complete_tail_dominates_direct_samples')
    t, u, M, lam, h1, h2, e1, e2 = sp.symbols('t u M lam h1 h2 e1 e2')
    minus, plus = M-lam*t+h1+e1, M+lam*u+h2+e2
    ck(sp.expand(u*minus+t*plus-(t+u)*M-u*h1-t*h2-u*e1-t*e2) == 0,
       'both_root_weighted_elimination_retains_two_errors')
    ck(sp.expand(plus-minus-lam*(t+u)-h2+h1-e2+e1) == 0,
       'both_root_subtraction_signs')


def actual_prechecks():
    ctx.prec = 60000
    inp = read('r519/input.json')
    ck(sha(ROOT/'r519/input.json') ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'same_original_input')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S) and aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'same_phase_and_moving_coefficient')
    cc = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B, P = 5*q+q0, 5*U0+U1
    D7, P7 = 34*q+7*q0, 34*U0+7*U1
    D, p = 107*q+22*q0, 107*U0+22*U1
    parent, inv = Q(p, D), 73*q+15*q0
    ck(U1*q-U0*q0 == 1 and D == B+3*D7 and p == P+3*P7,
       'actual_parent_full_physical_chart')
    ck(p*inv % D == 1 and inv == D-D7,
       'actual_parent_modular_inverse')
    for i in range(1, 24):
        v = Q(216+i*4, 100)
        w = (7*v+1)/(34*v+5)
        x = (U0+U1*w)/(q+q0*w)
        sn = D*D*(x-parent)
        ck(x == (P7*v+P)/(D7*v+B), 'exact_new_chart_on_both_sides')
        ck(sn == (v-3)/(1+Q(D7, D)*(v-3)), 'physical_displacement_keeps_denominator')
        if sn:
            ck(Q(inv, D)+1/sn == 1+1/(v-3), 'actual_reciprocal_phase')
    c2, c3 = map(ab, budget(Q(A, S), 2**480))
    b2, b3 = map(ab, budget(Q(A, S), 2**496))
    g2, g3 = map(ab, budget(Q(A, S), S-1))
    mu, K, BB = arb(1)/(6*arb(S)**2), arb(2**480), arb(2**496)
    source = mu/K+2*b2/(K+1)**2+2*g2/(BB+1)**2+abs(ab(aq))/3*(2*b3/(K+1)**3+2*g3/(BB+1)**3)
    h, n0 = arb(1)/90, arb(2**472+1)
    def tail(J):
        T = (J*h).exp()
        ck(n0*T > 3, 'native_safe_tail_monotone_domain')
        return (c2+mu*(2**480-2**472)/2+abs(ab(aq))*c3/(3*n0))*\
               (-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    ck(tail(-29193) < arb('1e-287') < tail(-29194),
       'independent_safe_tail_terminal_is_minimal')
    T = (-29454*h).exp()
    left = mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18
    Y = arb(read('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    U = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    KK = -2*arb(D).log()+c+arb(2).log()+delta+1
    window = U+(2*arb(D)).log()-(U+KK).log()
    ck(delta < arb(1)/4 and U+KK > 1 and window > arb('3.8127e4088'),
       'unchanged_two_root_negative_level_window')
    return {'next_cutoff_bits':480, 'next_auxiliary_bits':496,
            'same_left':29454, 'last_new_difference_j':-29193,
            'new_difference_nodes':262, 'safe_new_difference_tail':st(tail(-29193)),
            'complete_new_source_debit':st(source), 'complete_new_left_debit':st(left),
            'physical_denominator_digits':len(str(D)),
            'original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
            'negative_level_log_window_lower':st(window.lower())}


def final_controls(pre):
    ctx.prec = 4096
    src, saved, old = read('r632/refined_source.json'), read('r632/fixed_parent_level.json'), read('r630/refined_source.json')
    program = ROOT/'r632/fixed_parent_acquisition.py'
    ck(src['program_sha256'] == saved['program_sha256'] == sha(program),
       'actual_new_producer_binding')
    ck(saved['source_sha256'] == sha(ROOT/'r632/refined_source.json')
       and src['old_source_sha256'] == sha(ROOT/'r630/refined_source.json'),
       'actual_new_and_old_source_bindings')
    for name, digest in src['dependency_sha256'].items():
        ck(sha(ROOT/name) == digest, 'all_new_source_dependency_bindings')
    for name, digest in saved['supplier_sha256'].items():
        ck(sha(ROOT/name) == digest, 'all_new_physical_supplier_bindings')
    ck((src['old_K_bits'], src['K_bits'], src['B_bits'], src['left'], src['h'])
       == (472, 480, 496, 29454, '1/90'), 'actual_new_grid_identity')
    ck(src['right'] == old['right'] and src['strip_half_width'] == old['strip_half_width'],
       'same_old_right_and_strip')
    errors = src['error_components']
    ck(set(errors) == set(old['error_components']) | {'omitted_r632_cutoff_increment'}
       and len(errors) == 15 and all(arb(v) > 0 for v in errors.values()),
       'all_old_fourteen_obligations_plus_new_positive_omission')
    for key, value in old['error_components'].items():
        if key not in ('left', 'source'):
            ck(errors[key] == value, 'all_untargeted_old_debits_byte_exact')
    ck(src['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'],
       'reverse_conversion_allowance_preserved')
    for key, prekey in [('left', 'complete_new_left_debit'),
                        ('source', 'complete_new_source_debit'),
                        ('omitted_r632_cutoff_increment', 'safe_new_difference_tail')]:
        ck(arb(errors[key]).overlaps(arb(pre[prekey])),
           'all_changed_complete_allowances_independently_recomputed')
    ck([row['j'] for row in src['selected_nodes']] == list(range(-29454, -29192))
       and src['nodes'] == 262, 'every_original_grid_difference_row_exactly_once')
    inp = read('r519/input.json')
    A, S = int(inp['A']), int(inp['S'])
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    correction = sum((arb(row['value']) for row in src['selected_nodes']), arb(0))/90
    ck(correction.overlaps(arb(src['correction']))
       and abs(correction-arb(src['correction'])) < arb('1e-650'),
       'all_262_signed_serialized_rows_sum_to_saved_correction')
    finite = arb(old['finite_grid'])+correction
    ck(finite.overlaps(arb(src['finite_grid'])) and abs(finite-arb(src['finite_grid'])) < arb('2e-289'),
       'same_retained_finite_carrier_plus_literal_signed_difference')
    spec = spec_from_file_location('r632_native_scalar', ROOT/'r501/review/scalar_flatten.py')
    scalar = module_from_spec(spec)
    spec.loader.exec_module(scalar)
    rows = {row['j']: row for row in src['selected_nodes']}
    for j in (-29454, -29411, -29368, -29324, -29281, -29237, -29193):
        t = (arb(j)/90).exp()
        def value(bits):
            return scalar.scalar(A, S, 2**bits+1, ab(aq),
                                 lambda c: (-c*t).exp(), arb,
                                 lambda c: (-c*t).expm1())
        independent = (value(480)-value(472))*t**3/2
        saved_node = arb(rows[j]['value'])
        ck(independent.overlaps(saved_node) and abs(independent-saved_node) < arb('1e-550'),
           'native_original_phase_node_independently_resampled_with_scalar_code')
    ctx.prec = 60000
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    ck(arb(src['analytic_radius']).contains(analytic),
       'complete_15_debit_sum_outward_serialized')
    reconstructed = arb(src['finite_grid'])+arb(0, analytic.upper())
    source = reconstructed.union(arb(src['complete_source']))
    ck(source.contains(reconstructed) and source.contains(arb(src['complete_source'])),
       'consumer_keeps_both_stored_and_reconstructed_complete_balls')
    ck(arb(old['complete_source']).contains(source), 'complete_refined_source_nested')
    cc = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B, P = 5*q+q0, 5*U0+U1
    D, p = 107*q+22*q0, 107*U0+22*U1
    parent, alpha, theta = Q(p, D), Q(P, B), Q(q, B)
    ck(saved['parent'] == [str(p), str(D)], 'consumer_uses_full_actual_parent')
    sm = read('r519/smooth.json')
    Y = arb(read('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(sm['smooth_floor_places'] == 4037, 'complete_original_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    def level(x):
        d = ab(x-yc)
        transport = abs(d)*(arb(31)/2-abs(d).log())
        coordinate = arb(sm['original_window_coordinate'])+Y*d
        ck(-1 < coordinate < 1, 'complete_original_transport_window')
        return smooth-source+Y*d+arb(0, green)+arb(0, transport.upper())
    Fp, Fa = level(parent), level(alpha)
    ck(Fp > 0 and Fp.lower() > arb('2.47e-283') and Fp.upper() < arb('3.65e-283'),
       'same_original_fixed_T0_positive_parent_separation')
    ck(Fp.overlaps(arb(saved['same_fixed_T0_level'])), 'independent_level_matches_saved_complete_ball')
    qbase = 4*q+q0
    E2 = 2*(2+arb(qbase).log()+5/Y)/arb(qbase)**2+8/arb(qbase)**3+2/arb(qbase)**4
    tlo, thi = (-Fa.upper()-2*E2)*arb(B)**2/Y, (-Fa.lower()+2*E2)*arb(B)**2/Y
    ck(tlo > 0 and 5*arb(B)-q0*thi > 0, 'exact_inverse_chart_positive_domain')
    w = lambda t: (arb(B)+q*t)/(5*arb(B)-q0*t)
    blo, bhi = ab(theta)+1/thi, ab(theta)+1/tlo
    vlo, vhi = 1/(bhi-7), 1/(blo-7)
    ck(7 < blo < bhi < 8 and 2 < vlo < vhi < 3,
       'complete_native_envelope_selects_only_left_same_side_cell')
    ck(Fp.lower() > 2*E2, 'positive_level_margin_exceeds_complete_native_loss')
    for values, key in [((w(tlo).lower(), w(thi).upper()), 'native_w_strip'),
                         ((blo.lower(), bhi.upper()), 'reciprocal_beta_strip'),
                         ((vlo.lower(), vhi.upper()), 'next_v_strip')]:
        for rebuilt, serialized in zip(values, saved[key]):
            ck(rebuilt.overlaps(arb(serialized)), 'all_native_band_endpoints_independently_rebuilt')
    ck(not src['fixed_T0_changed'] and not src['literal_N_changed']
       and not saved['fixed_T0_changed'] and not saved['literal_N_changed'],
       'same_fixed_level_and_literal_original_cutoff')
    ck(saved['same_side_pairs_unresolved'] and not saved['original_pair_excluded']
       and not saved['physical_realization_verified'] and not saved['Lean_acceptance_claimed'],
       'no_general_pair_or_infinite_supplier_or_Lean_claim')
    return {'same_fixed_T0_level_bounds':[st(Fp.lower()), st(Fp.upper())],
            'complete_analytic_radius':st(analytic), 'retained_source_radius':st(source.rad()),
            'reciprocal_beta_strip':[st(blo.lower()), st(bhi.upper())],
            'next_v_strip':[st(vlo.lower()), st(vhi.upper())],
            'native_error_2E2':st(2*E2),
            'sampled_new_source_nodes':7, 'source_sha256':sha(ROOT/'r632/refined_source.json'),
            'physical_consumer_sha256':sha(ROOT/'r632/fixed_parent_level.json')}


def main():
    exact_controls()
    pre = actual_prechecks()
    final = final_controls(pre)
    out = {'scope':'independent finite controls; infinite physical suppliers assumed',
           'program_sha256':sha(Path(__file__)), 'pre_acquisition':pre, 'final_reconstruction':final,
           'assertions':dict(COUNT), 'total_assertions':sum(COUNT.values()),
           'infinite_physical_realization_verified':False,
           'original_pair_exclusion_claimed':False, 'Lean_acceptance_claimed':False}
    (HERE/'independent_source.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'pre_acquisition':pre, 'final_reconstruction':final,
                      'total_assertions':out['total_assertions']}, indent=2))


if __name__ == '__main__':
    main()
