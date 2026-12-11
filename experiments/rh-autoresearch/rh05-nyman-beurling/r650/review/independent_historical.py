"""Independent quarter-weight signed historical-bank controls.

Finite directed calculations do not establish the infinite physical
reconstruction, original root existence, or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import math
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
STAGES = [('omitted_r632_cutoff_increment', 472, 480, -29159, -29146),
          ('omitted_r593_cutoff_increment', 416, 424, -25533, -25530),
          ('omitted_r608_cutoff_increment', 456, 464, -28099, -28093),
          ('omitted_r602_cutoff_increment', 432, 440, -26553, -26549)]


def ck(ok, label):
    assert ok, label
    COUNT[label] += 1


def read(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=650): return x.str(digits, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def bern(x, k):
    x -= math.floor(x)
    return x*x-x+Q(1, 6) if k == 2 else x**3-Q(3, 2)*x*x+x/2


def small_controls():
    ctx.prec = 1536
    prefix = load('ind650_small_prefix', 'r632/review/independent_source.py')
    jet = load('ind650_small_jet', 'r501/flattened_laplace.py')
    for den in range(4, 18):
        for num in (1, den//2, den-1):
            if math.gcd(num, den) != 1:
                continue
            phase = Q(num, den)
            old, new = max(1, den//4), den-1
            C2, C3 = map(ab, prefix.budget(phase, new))
            mu = arb(1)/(6*den*den)
            for aq in (Q(-1), Q(-1, 7)):
                a, n0, hh = ab(aq), arb(old+1), arb(1)/3
                ev = {n: jet.Evaluator(n+1, num, den) for n in (old, new)}
                coeff = C2+mu*(new-old)/2+abs(a)*C3/(3*n0)
                J = 7
                T = (J*hh).exp()
                tail = coeff*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
                total = arb(0)
                for j in range(J+1, J+16):
                    t = (j*hh).exp()
                    direct = t**3/2*sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                        -a*ab(bern(n*phase, 3))/3) for n in range(old+1, new+1)), arb(0))
                    got = t**3/2*(jet.extract(ev[new].nested(t), a)-jet.extract(ev[old].nested(t), a))
                    ck(got.overlaps(direct), 'small_nested_jet_literal_B2_B3')
                    ck(abs(direct) < coeff*n0*t**3*(-n0*t).exp(), 'small_complete_pointwise_Abel_bound')
                    total += hh*abs(direct)/4
                ck(n0*T > 3 and total < tail, 'small_quarter_weight_complete_tail')


def acquire():
    ctx.prec = 4096
    inp, old, prior = [read(p) for p in ('r519/input.json', 'r648/refined_source.json', 'r649/twenty_integral_return.json')]
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED, 'original_input_bound')
    ck(prior['supplier_sha256']['r648/refined_source.json'] == sha(ROOT/'r648/refined_source.json'), 'prior_return_source_bound')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) == (488, 504, '1/360', '3*pi/8'), 'unchanged_actual_source_geometry')
    A, S = int(inp['A']), int(inp['S'])
    phase, yc = Q(A, S), Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == phase, 'literal_original_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))) and abs(aq) < 1, 'full_physical_moving_coefficient')
    prefix = load('ind650_prefix', 'r632/review/independent_source.py')
    reference = load('ind650_prefix_reference', 'r563/denominator_discrepancy.py')
    jet = load('ind650_jet', 'r501/flattened_laplace.py')
    ev = {n: jet.Evaluator(2**n+1, A, S) for n in set(b for _, o, n, _, _ in STAGES for b in (o, n))}
    a, mu = ab(aq), arb(1)/(6*arb(S)**2)
    errors, parts, stages, rows = dict(old['error_components']), {}, {}, []
    start = time.perf_counter()
    for key, ob, nb, last, end in STAGES:
        proposal = next(x for x in prior['next_four_historical_banks'] if x['debit'] == key)
        ck((proposal['old_bits'], proposal['new_bits'], proposal['first_j'], proposal['last_j']) == (ob, nb, last+1, end), 'specified_historical_bank_matches_saved_proposal')
        c2, c3 = prefix.budget(phase, 2**nb)
        rb = reference.budget(phase, 2**nb)
        ck(c2 == rb['C2'] and c3 == rb['C3'], 'independent_exact_all_prefix_budget_agrees')
        C2, C3, n0 = ab(c2), ab(c3), arb(2**ob+1)
        mean = mu*(2**nb-2**ob)/2
        coeff = C2+mean+abs(a)*C3/(3*n0)
        def tail(j):
            T = (arb(j)/90).exp()
            ck(n0*T > 3, 'complete_historical_tail_monotonicity_domain')
            return coeff*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(tail(last).overlaps(arb(errors[key])), 'old_debit_reconstructed_with_mean_and_quarter_weight')
        ck(tail(end) < arb('1e-292') < tail(end-1), 'minimal_proposed_new_tail_endpoint')
        ck(mean > 0, 'positive_rational_mean_kept')
        block = arb(0)
        for j in range(last+1, end+1):
            t = (arb(j)/90).exp()
            value = t**3/720*(jet.extract(ev[nb].nested(t), a)-jet.extract(ev[ob].nested(t), a))
            ck(value.is_finite() and value.rad() < arb('1e-600'), 'independent_actual_signed_weighted_node')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'node_serialization_outward')
            rows.append({'stage': key, 'old_bits': ob, 'new_bits': nb, 'j': j, 'weighted_value': encoded})
            block += value
        ck(abs(block)+tail(end) < arb(errors[key]), 'signed_block_and_complete_tail_nested_in_old_debit')
        parts[key], errors[key] = st(block), st(tail(end), 180)
        stages[key] = {'old_bits': ob, 'new_bits': nb, 'old_last_j': last, 'new_last_j': end,
                       'nodes': end-last, 'mean': st(mean, 180), 'residual': errors[key]}
        print(json.dumps({'stage': key, 'nodes': end-last, 'seconds': time.perf_counter()-start}), flush=True)
    ck(len(rows) == 26 == len({(r['stage'], r['j']) for r in rows}), 'complete_26_distinct_new_historical_nodes')
    for key, value in old['error_components'].items():
        ck(arb(errors[key]) > 0, 'every_twenty_analytic_debits_positive')
        if key not in parts:
            ck(errors[key] == value, 'sixteen_other_debits_byte_exact')
    ck(len(errors) == 20 and errors['source'] == old['error_components']['source'], 'full_infinite_source_tail_and_all_debits_retained')
    correction = sum((arb(v) for v in parts.values()), arb(0))
    raw_finite = arb(old['finite_grid'])+correction
    encoded_finite = st(raw_finite)
    finite = arb(encoded_finite)
    ck(finite.contains(raw_finite) and finite.rad() >= arb(old['finite_grid']).rad(), 'serialized_finite_radius_never_deleted')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_refined_source_nested')
    return {'input_sha256': FIXED, 'previous_source_sha256': sha(ROOT/'r648/refined_source.json'),
            'stages': stages, 'selected_nodes': rows, 'parts': parts, 'correction': st(correction),
            'finite_grid': encoded_finite, 'raw_finite_radius': st(raw_finite.rad(), 180),
            'serialized_finite_radius': st(finite.rad(), 180), 'error_components': errors,
            'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
            'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
            'actual_coordinates': 'j/90', 'actual_weight': '1/360'}


def consume(src):
    ctx.prec = 60000
    inp, sm, phy, native, prior = [read(p) for p in ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json', 'r649/twenty_integral_return.json')]
    center = native['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    u0 = int(Q(*map(int, center['r']))*q)
    u1 = (u0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    d8, p8 = 16885*q+3471*q0, 16885*u0+3471*u1
    d9, p9 = 39554*q+8131*q0, 39554*u0+8131*u1
    ck(u1*q-u0*q0 == 1 and p9*d8-p8*d9 == 1, 'full_original_positive_chart')
    physical = lambda z: (p9*z+p8)/(d9*z+d8)
    parent = physical(Q(19, 2))
    D, p = 19*d9+2*d8, 19*p9+2*p8
    inv = 9*d9+d8
    w = Q(161431, 785296)
    ck(parent == Q(p, D) == (u0+u1*w)/(q+q0*w) and D == 785296*q+161431*q0, 'literal_parent_full_numerator_denominator')
    ck(p*inv % D == 1 and inv == d8+9*d9, 'full_parent_modular_inverse')
    ck(len(str(D)) == 1461 and len(str(((1000*parent+1)/(2001*parent+2)).denominator)) == 4096, 'both_full_physical_denominator_sizes')
    for i in range(1, 30):
        for sign in (-1, 1):
            eps = sign*Q(i, 100000)
            displacement = D*D*(physical(Q(19, 2)+eps)-parent)
            ck(displacement == 4*eps/(1+Q(2*d9, D)*eps), 'both_parent_displacement_orientations')
            ck(Q(inv, D)+1/displacement == Q(1, 2)+1/(4*eps), 'both_parent_reciprocal_phases')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(), sum((arb(x).upper() for x in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(x).upper() for x in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        disp = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*disp < 1, 'same_original_fixed_T0_window')
        transport = abs(disp)*(arb(31)/2-abs(disp).log())
        return smooth-source+Y*disp+arb(0, green)+arb(0, transport.upper())
    value = level(parent)
    # Use the unencoded live parent interval, retaining source serialization.
    threshold = (value.rad().upper()-abs(value.mid()))/2
    ranked = sorted(((arb(v).upper(), k) for k, v in src['error_components'].items()), reverse=True)
    top_one = ranked[0][0]
    top_two = sum((v for v, _ in ranked[:2]), arb(0))
    with_finite = sorted(ranked+[(arb(src['finite_grid']).rad().upper(), 'actual_inherited_finite_radius')], reverse=True)
    top_two_with_finite = sum((v for v, _ in with_finite[:2]), arb(0))
    ck(value.contains(0) and top_one < threshold, 'every_single_component_obstructed_in_fixed_additive_radius_model')
    ck(top_two < threshold and top_two_with_finite < threshold, 'every_two_components_obstructed_in_fixed_additive_radius_model')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    U = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    K = -2*arb(D).log()+c+arb(2).log()+delta+1
    window = U+(2*arb(D)).log()-(U+K).log()
    ck(delta < arb(1)/4 and U+K > 1, 'full_parent_straddle_window_domain')
    negative_log = -(-value).log() if value < 0 else None
    excluded = bool(value > 0 or (negative_log is not None and negative_log < window))
    fa = level(Q(5*u0+u1, B))
    qsub = 4*q+q0
    E2 = 2*(2+arb(qsub).log()+5/Y)/arb(qsub)**2+8/arb(qsub)**3+2/arb(qsub)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t: (470-(181+470*ab(H))*t)/((424+1101*ab(H))*t-1101)
    zl, zu = inverse(tlo), inverse(thi)
    ck(tlo > 0 and zl < zu and 9 < zl < zu < 10, 'same_two_root_tube_not_a_replaced_center')
    ck(zl > arb(prior['actual_Z_band'][0]) and zu < arb(prior['actual_Z_band'][1]), 'strictly_nested_same_root_Z_band')
    if value > 0:
        ck(zu < arb(19)/2, 'positive_parent_selects_lower_positive_orientation_Z_branch')
    if value < 0:
        ck(zl > arb(19)/2, 'negative_parent_selects_upper_positive_orientation_Z_branch')
    L, R = Q('9.20651218397258'), Q('9.96428140438066')
    for i in range(1, 15):
        for j in range(i+1, 17):
            l, u = L+(R-L)*Q(i, 18), L+(R-L)*Q(j, 18)
            gap = physical(u)-physical(l)
            ck(gap > 0 and u-l == gap*(d9*l+d8)*(d9*u+d8), 'full_physical_same_pair_gap')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1, 2) <= N*gap < 1, 'literal_original_N_not_chart_gap_cutoff')
            ck(1/(4*N*(u-l)) == 1/(4*N*gap*(d9*l+d8)*(d9*u+d8)), 'literal_N_tail_complete_denominators')
    return {'parent_native_w': str(w), 'parent_Z': '19/2', 'physical_denominator_digits': 1461,
            'original_H_denominator_digits': 4096, 'level_bounds': [st(value.lower(), 180), st(value.upper(), 180)],
            'sign': 'positive' if value > 0 else 'negative' if value < 0 else 'unresolved',
            'parent_endpoint_and_straddle_conditionally_excluded': excluded,
            'parent_straddle_log_window_lower': st(window.lower(), 180),
            'negative_log_inverse_upper': st(negative_log.upper(), 180) if negative_log is not None else None,
            'native_t_band': [st(tlo.lower(), 180), st(thi.upper(), 180)],
            'actual_Z_band': [st(zl.lower(), 180), st(zu.upper(), 180)],
            'scalar_refinement_threshold': st(threshold, 180),
            'largest_analytic_component': [ranked[0][1], st(top_one, 180)],
            'largest_two_analytic_components': [[k, st(v, 180)] for v, k in ranked[:2]],
            'largest_two_analytic_sum': st(top_two, 180),
            'largest_two_including_finite_sum': st(top_two_with_finite, 180),
            'single_component_obstruction_margin': st(threshold-top_one, 180),
            'two_component_obstruction_margin': st(threshold-top_two, 180),
            'two_component_including_finite_obstruction_margin': st(threshold-top_two_with_finite, 180),
            'two_component_uniform_obstruction_proved': True,
            'inherited_gap_log_lower': prior['necessary_gap_log_lower'],
            'all_twenty_allowances_retained': True, 'both_original_root_equations_retained': True,
            'literal_N_changed': False, 'fixed_T0_changed': False, 'original_pair_excluded': False,
            'physical_realization_verified': False, 'Lean_acceptance_claimed': False}


def main():
    small_controls()
    source = acquire()
    consumer = consume(source)
    out = {'scope': 'conditional finite directed independent review; infinite reconstruction unproved',
           'program_sha256': sha(Path(__file__)),
           'dependency_sha256': {p: sha(ROOT/p) for p in ('r519/input.json', 'r648/refined_source.json',
               'r649/twenty_integral_return.json', 'r632/review/independent_source.py',
               'r501/flattened_laplace.py', 'r563/denominator_discrepancy.py',
               'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json')},
           'source': source, 'consumer': consumer, 'assertions': dict(COUNT),
           'total_assertions': sum(COUNT.values()), 'derived_and_written_before_reading_owner': True}
    (HERE/'independent_historical.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'consumer': consumer, 'total_assertions': sum(COUNT.values())}, indent=2), flush=True)


if __name__ == '__main__':
    main()
