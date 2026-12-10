"""Independent finite controls for the original-grid left acquisition.

The physical/source suppliers remain assumptions. These finite checks
establish neither original-root existence nor Lean/kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib
import json
import math
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(ok, key):
    assert ok, key
    COUNT[key] += 1


def load(name, file):
    s = spec_from_file_location(name, ROOT/file)
    m = module_from_spec(s)
    s.loader.exec_module(m)
    return m


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads((ROOT/p).read_text())


def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def st(x, n=180):
    return x.str(n, more=True)


def bern(x, r):
    x -= math.floor(x)
    return x*x-x+Q(1, 6) if r == 2 else x**3-Q(3, 2)*x*x+x/2


def exact_and_small_controls():
    ctx.prec = 1536
    prefix = load('r634_independent_prefix', 'r632/review/independent_source.py')
    scalar = load('r634_independent_scalar', 'r501/review/scalar_flatten.py')
    for den in range(3, 18):
        for num in (1, den//2, den-1):
            if math.gcd(num, den) != 1:
                continue
            phase = Q(num, den)
            K = den-1
            c2, c3 = map(ab, prefix.budget(phase, K))
            mu = arb(1)/(6*den*den)
            for aq in (Q(-1), Q(-1, 7)):
                # Exact rational geometric tests are independent of Arb's
                # exponential and of the producer's paired evaluator.
                power = Q(2, 3)
                got = scalar.scalar(num, den, K+1, aq, lambda n: power**n, Q)
                want = sum(((n*bern(n*phase, 2)-aq*bern(n*phase, 3)/3)*power**n
                            for n in range(1, K+1)), Q(0))
                ck(got == want, 'literal_finite_Bernoulli_scalar_identity')
                for tq in (Q(1, 100), Q(2, 7), Q(3)):
                    t = ab(tq)
                    w = [arb(n)*(-n*t).exp() for n in range(1, K+1)]
                    # Includes the finite terminal endpoint in Abel variation.
                    variation = w[-1]+sum((abs(w[j]-w[j+1])
                                                         for j in range(K-1)), arb(0))
                    ck(variation < 2/(arb(1).exp()*t), 'B2_full_Abel_variation_budget')
                    direct = sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                                -ab(aq)*ab(bern(n*phase, 3))/3)
                                  for n in range(1, K+1)), arb(0))*t**3/2
                    majorant = mu*t/2+c2*t*t/arb(1).exp()+abs(ab(aq))*c3*t**3/6
                    ck(abs(direct) < majorant, 'complete_positive_left_majorant')
                h = arb(1)/3
                M = 9
                T = (-M*h).exp()
                left = mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18
                absolute_partial = arb(0)
                for j in range(-M-45, -M):
                    t = (j*h).exp()
                    value = sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                                -ab(aq)*ab(bern(n*phase, 3))/3)
                                  for n in range(1, K+1)), arb(0))*t**3/2
                    absolute_partial += h*abs(value)
                ck(absolute_partial < left, 'left_omitted_grid_absolute_sum_control')
                # For each t^k majorant component the geometric grid sum
                # divided by its integral is kh/(exp(kh)-1), strictly <1.
                for k in (1, 2, 3):
                    ck(k*h/((k*h).exp()-1) < 1,
                       'left_grid_integral_direction_and_included_endpoint')


def prechecks():
    ctx.prec = 4096
    inp = read('r519/input.json')
    ck(sha(ROOT/'r519/input.json') == FIXED, 'original_input_binding')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    A, S = int(inp['A']), int(inp['S'])
    ck(yc % 1 == Q(A, S), 'literal_original_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001)))
       and abs(aq) <= 1, 'literal_original_moving_coefficient')
    independent = load('r634_prefix_pre', 'r632/review/independent_source.py')
    c2, c3 = map(ab, independent.budget(Q(A, S), 2**480))
    mu = arb(1)/(6*arb(S)**2)

    def left(M):
        T = (-arb(M)/90).exp()
        return mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18

    M = 29454
    while not left(M) < arb('1e-287'):
        M += 1
    ck(left(M) < arb('1e-287') < left(M-1), 'minimal_native_left_endpoint')
    ctx.prec = 60000
    cc = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    P2, D2 = 73*U0+15*U1, 73*q+15*q0
    P7, D7 = 34*U0+7*U1, 34*q+7*q0
    p, D = 467*U0+96*U1, 467*q+96*q0
    inv = 180*q+37*q0
    ck(U1*q-U0*q0 == 1 and P2*D7-P7*D2 == -1,
       'exact_reversed_physical_chart')
    ck(p == 5*P2+3*P7 and D == 5*D2+3*D7,
       'full_physical_parent_at_W_5_over_3')
    ck(inv == 2*D2+D7 and p*inv % D == 1,
       'exact_full_physical_modular_inverse')
    parent = Q(p, D)
    ck(parent == (U0+U1*Q(96, 467))/(q+q0*Q(96, 467)),
       'actual_unreplaced_parent_coordinate')
    for i in range(1, 19):
        for sign in (-1, 1):
            eps = sign*Q(i, 300)
            W = Q(5, 3)+eps
            v = 2+1/W
            w = (7*v+1)/(34*v+5)
            x = (U0+U1*w)/(q+q0*w)
            ck(x == (P2*W+P7)/(D2*W+D7), 'actual_W_chart_samples')
            s = D*D*(x-parent)
            ck(s == -9*eps/(1+Q(3*D2, D)*eps),
               'full_physical_displacement_both_orientations')
            ck(Q(inv, D)+1/s == Q(1, 3)-1/(9*eps),
               'physical_reciprocal_phase_both_orientations')
            ck((x-parent)*eps < 0, 'reversed_physical_orientation')
    ck(len(str(D)) == 1458, 'physical_denominator_digits')
    ck(len(str(((1000*parent+1)/(2001*parent+2)).denominator)) == 4093,
       'original_H_argument_denominator_digits')
    Y = arb(read('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    constant = 1-(2*arb.pi()).log()+arb.const_euler()
    d = 5*arb(D)/Y
    up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-constant-1
    kp = -2*arb(D).log()+constant+arb(2).log()+d+1
    window = up+(2*arb(D)).log()-(up+kp).log()
    ck(d < arb(1)/4 and up+kp > 1 and window > arb('1.66404196805348e4089'),
       'complete_same_original_two_root_straddle_window')
    result = {'minimal_left':M, 'new_grid_nodes':M-29454,
              'new_left_debit':st(left(M)), 'preceding_left_debit':st(left(M-1)),
              'physical_denominator_digits':len(str(D)),
              'original_H_denominator_digits':4093,
              'original_negative_level_log_window':st(window),
              'supplier_realization_proved':False,'Lean_acceptance_claimed':False}
    return result


def final_controls(file):
    """Only run after the independent prechecks have been reported."""
    ctx.prec = 4096
    source = json.loads(file.read_text())
    old = read('r632/refined_source.json')
    ck(source['program_sha256'] == sha(ROOT/'r634/left_carrier_extension.py')
       and source['previous_source_sha256'] == sha(ROOT/'r632/refined_source.json'),
       'current_producer_and_old_source_bindings')
    for path, expected in source['dependency_sha256'].items():
        ck(sha(ROOT/path) == expected, 'current_actual_evaluator_dependency_binding')
    ck(source['input_sha256'] == FIXED, 'source_keeps_original_input')
    ck((source['K_bits'], source['B_bits'], source['left'], source['h'])
       == (480, 496, 29845, '1/90'), 'same_cutoffs_new_left_original_grid')
    ck(len(source['error_components']) == len(old['error_components']) == 15,
       'all_fifteen_debit_obligations')
    ck(source['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius']
       and arb(source['raw_finite_radius']) > arb(old['raw_finite_radius']),
       'reverse_conversion_and_inherited_finite_radius_preserved')
    ck((source['source_prefix_budget_bits'], source['source_interval_prefix_factor']) == (496, 2),
       'unchanged_complete_cutoff_prefix_range_and_interval_factor')
    ck(not source['source_floor_phase_changed'] and not source['fixed_T0_changed']
       and not source['literal_N_changed'], 'same_phase_fixed_level_and_literal_N')
    for key, value in old['error_components'].items():
        if key != 'left':
            ck(source['error_components'][key] == value,
               'all_fourteen_untargeted_debits_byte_exact')
    ck(arb(source['error_components']['left']) > 0,
       'recomputed_left_debit_positive')
    rows = source['selected_nodes']
    indices = [row['j'] for row in rows]
    ck(indices == list(range(-29845, -29454)), 'each_new_original_grid_node_once')
    summed = sum((arb(row['value']) for row in rows), arb(0))/90
    ck(arb(source['correction']).contains(summed)
       or arb(source['correction']).overlaps(summed), 'independent_selected_node_sum')
    ck((arb(old['finite_grid'])+arb(source['correction'])).overlaps(
       arb(source['finite_grid'])), 'old_finite_carrier_and_signed_left_extension')
    inp = read('r519/input.json')
    A, S = int(inp['A']), int(inp['S'])
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    prefix = load('r634_independent_final_prefix', 'r632/review/independent_source.py')
    c2, c3 = map(ab, prefix.budget(Q(A, S), 2**480))
    mu = arb(1)/(6*arb(S)**2)
    T = (-arb(29845)/90).exp()
    left = mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18
    ck(arb(source['error_components']['left']).contains(left),
       'independently_recomputed_left_debit')
    scalar = load('r634_final_native_scalar', 'r501/review/scalar_flatten.py')
    native_rows = []
    for i in sorted(set([0, 1, len(rows)//4, len(rows)//2,
                         3*len(rows)//4, len(rows)-2, len(rows)-1])):
        row = rows[i]
        t = (arb(row['j'])/90).exp()
        value = scalar.scalar(A, S, 2**480+1, ab(aq),
                              lambda n: (-n*t).exp(), arb,
                              lambda n: (-n*t).expm1())*t**3/2
        ck(value.overlaps(arb(row['value'])) and abs(value-arb(row['value'])) < arb('1e-450'),
           'independent_native_scalar_node')
        native_rows.append({'j':row['j'], 'scalar_value':st(value)})
    analytic = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    rebuilt = arb(source['finite_grid'])+arb(0, analytic.upper())
    complete = rebuilt.union(arb(source['complete_source']))
    ck(arb(old['complete_source']).contains(complete),
       'entire_serialized_and_rebuilt_source_nested')
    ctx.prec = 60000
    native = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    U0 = int(Q(*map(int, native['r']))*q)
    U1 = (U0*q0+1)//q
    B, P = 5*q+q0, 5*U0+U1
    parent = Q(467*U0+96*U1, 467*q+96*q0)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    sm = read('r519/smooth.json')
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    ck(sm['smooth_floor_places'] == 4037, 'original_smooth_floor_precision')
    Y = arb(read('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    # Reconstruct at high precision; use the UNION, never replace a
    # serialized radius by the smaller recomputed analytic radius.
    analytic = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    complete = (arb(source['finite_grid'])+arb(0, analytic.upper())).union(
        arb(source['complete_source']))

    def level(x):
        d = ab(x-yc)
        r = abs(d)
        loss = r*(arb(31)/2-r.log())
        coord = arb(sm['original_window_coordinate'])+Y*d
        ck(-1 < coord < 1, 'same_original_physical_window')
        return smooth-complete+Y*d+arb(0, green)+arb(0, loss.upper())

    value = level(parent)
    ck(not value.contains(0), 'same_fixed_T0_parent_level_separates_zero')
    reported = read('r634/fixed_parent_level.json')
    ck(reported['program_sha256'] == sha(ROOT/'r634/left_carrier_extension.py')
       and reported['source_sha256'] == sha(file), 'current_physical_consumer_bindings')
    for path, expected in reported['supplier_sha256'].items():
        ck(sha(ROOT/path) == expected, 'current_original_physical_supplier_binding')
    r = abs(ab(parent-yc))
    transport = r*(arb(31)/2-r.log())
    ck(arb(reported['transport_allowance']).contains(transport),
       'complete_original_parent_transport_allowance')
    ck(arb(reported['complete_Green_allowance']).contains(green),
       'maximum_stored_rebuilt_complete_Green_allowance')
    ck(arb(reported['level_bounds'][0]).contains(value.lower())
       and arb(reported['level_bounds'][1]).contains(value.upper()),
       'reported_parent_level_bounds_enclose_independent_consumer')
    alpha = Q(P, B)
    fa = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    ck(arb(reported['native_error_2E2']).contains(2*E2),
       'complete_native_error_allowance')
    tlow = (-fa.upper()-2*E2)*arb(B)**2/Y
    thigh = (-fa.lower()+2*E2)*arb(B)**2/Y
    wlow = (arb(B)+q*tlow)/(5*arb(B)-q0*tlow)
    whigh = (arb(B)+q*thigh)/(5*arb(B)-q0*thigh)
    blo, bhi = ab(Q(q, B))+1/thigh, ab(Q(q, B))+1/tlow
    vlo, vhi = 1/(bhi-7), 1/(blo-7)
    Wlo, Whi = 1/(vhi-2), 1/(vlo-2)
    ck(2 < vlo < vhi < 3 and 1 < Wlo < Whi < 2,
       'native_band_preserves_original_cell')
    ck(not (Wlo < arb(5)/3 < Whi), 'new_native_band_excludes_actual_parent')
    oldband = read('r632/fixed_parent_level.json')['native_w_strip']
    ck(arb(oldband[0]) < wlow < whigh < arb(oldband[1]),
       'new_native_band_nested_in_old')
    ck(value > 0 and Wlo > arb(5)/3,
       'positive_parent_level_and_reversed_chart_choose_same_root_side')
    ck(reported['parent_endpoint_roots_conditionally_excluded']
       and reported['parent_strict_straddles_conditionally_excluded']
       and reported['same_side_pairs_unresolved']
       and not reported['original_pair_excluded']
       and not reported['physical_realization_verified']
       and not reported['Lean_acceptance_claimed']
       and reported['verified_metric_delta'] == 0,
       'endpoint_straddle_and_unresolved_same_side_boundaries')
    return {'source_sha256':sha(file), 'native_scalar_checks':native_rows,
            'complete_analytic_radius':st(analytic), 'same_fixed_T0_level':st(value),
            'same_fixed_T0_level_bounds':[st(value.lower()), st(value.upper())],
            'sign':'positive' if value > 0 else 'negative',
            'native_w_band':[st(wlow.lower()), st(whigh.upper())],
            'native_beta_band':[st(blo.lower()), st(bhi.upper())],
            'native_v_band':[st(vlo.lower()), st(vhi.upper())],
            'native_W_band':[st(Wlo.lower()), st(Whi.upper())],
            'general_original_pair_exclusion_proved':False,
            'infinite_supplier_realization_proved':False, 'Lean_acceptance_claimed':False}


if __name__ == '__main__':
    exact_and_small_controls()
    result = prechecks()
    if len(sys.argv) > 1:
        result['final'] = final_controls(Path(sys.argv[1]))
    result.update(program_sha256=sha(Path(__file__)),
                  assertions=dict(COUNT), total_assertions=sum(COUNT.values()))
    (HERE/'independent_left.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
