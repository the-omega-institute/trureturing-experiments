"""Independent literal full-K left-bank extension and physical parent test.

No owner r648 artifact is read. Finite directed checks do not establish the
infinite physical reconstruction, original-pair exclusion or Lean acceptance.
Python>=3.12 and python-flint are required.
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
OLD = '607497b45757fa58d2ef86c01bbff93675c4da92add161589c460d60b3145a7d'


def ck(v, tag):
    assert v, tag
    COUNT[tag] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, n=650): return x.str(n, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def bern(x, degree):
    x -= math.floor(x)
    return x*x-x+Q(1, 6) if degree == 2 else x**3-Q(3, 2)*x*x+x/2


def supporting_small():
    ctx.prec = 1536
    jet = load('ind648_small_jet', 'r501/flattened_laplace.py')
    for phase, K in ((Q(1, 7), 6), (Q(5, 13), 12), (Q(22, 37), 36)):
        aa = -arb(2)/7
        ev = jet.Evaluator(K+1, phase.numerator, phase.denominator)
        for j in range(-27, -4, 2):
            t = (arb(j)/8).exp()
            direct = sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                -aa*ab(bern(n*phase, 3))/3) for n in range(1, K+1)), arb(0))*t**3/16
            ck(direct.overlaps(jet.extract(ev.flattened(t), aa)*t**3/16),
               'small_literal_finite_sum_agrees_with_independent_jet')
    h = Q(1,360)
    bank = list(range(-121344,-120625,2))
    ck(len(bank)==360 and all(j%2==0 for j in bank), 'actual_even_extension_360_nodes')
    for residue,first,last,old_first in ((0,-121344,-120628,-120624),(2,-121342,-120626,-120622)):
        coset = [j for j in bank if j%4==residue]
        ck(len(coset)==180 and coset[0]==first and coset[-1]==last and last+4==old_first,
           'exact_180_node_coset_adjacent_to_inherited_grid')
        for k in range(1,100):
            j=first-4*k
            ck(j%4==residue and Q(j+4,360)-Q(j,360)==4*h,
               'disjoint_following_omitted_coset_intervals')
        ck((old_first-first)*h==2, 'two_logarithmic_units_each_coset')


def acquire():
    ctx.prec = 3072
    inp, old = read('r519/input.json'), read('r647/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'literal_original_input')
    ck(sha(ROOT/'r647/refined_source.json') == OLD, 'exact_old_source')
    ck((old['K_bits'], old['B_bits'], old['h']) == (488, 504, '1/360'),
       'unchanged_full_source_and_auxiliary_cutoffs')
    A, S = int(inp['A']), int(inp['S'])
    phase = Q(A, S)
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    aa = ab(aq)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(yc % 1 == phase and aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'original_phase_and_both_full_moving_coefficient_denominators')
    jet = load('ind648_native_jet', 'r501/flattened_laplace.py')
    full = jet.Evaluator(2**488+1, A, S)
    values, total = [], arb(0)
    coset_totals={0:arb(0),2:arb(0)}
    for j in range(-121344, -120625, 2):
        t = (arb(j)/360).exp()
        ck(0 < arb(2**488)*t < 1024,
           'every_new_node_requires_literal_full_K_not_adaptive_assumption')
        value = jet.extract(full.flattened(t), aa)*t**3/720
        ck(value.is_finite() and value.rad() < arb('1e-600'),
           'every_independent_literal_full_K_weighted_value_finite')
        total += value
        coset_totals[j%4] += value
        values.append({'j': j, 'independent_full_K_weighted_value': st(value)})
    ck(len(values) == 360, 'literal_new_node_count')
    prefix = load('ind648_native_prefix', 'r643/review/independent_half_grid.py')
    C2, C3 = map(ab, prefix.prefix_budget(phase, 2**488))
    mu = arb(1)/(6*arb(S)**2)
    primitive = lambda T: mu*T/2+C2*T*T/(2*arb(1).exp())+abs(aa)*C3*T**3/18
    errors = dict(old['error_components'])
    new_tails={}
    for key, first, old_first in (('left',-121344,-120624),('odd_left',-121342,-120622)):
        oldtail=primitive((arb(old_first)/360).exp())/4
        newtail=primitive((arb(first)/360).exp())/4
        ck(arb(old['error_components'][key]).contains(oldtail),
           'independent_old_complete_coset_tail_reconstruction')
        ck(newtail < (-arb(2)).exp()*oldtail,
           'complete_positive_coefficient_coset_tail_contracts_by_exp_minus_two')
        errors[key]=st(newtail)
        new_tails[key]=st(newtail)
    for key, value in errors.items():
        ck(arb(value) > 0, 'every_twenty_component_debit_retained_positive')
        if key not in ('left','odd_left'):
            ck(value == old['error_components'][key], 'other_eighteen_components_byte_exact')
    ck(errors['source'] == old['error_components']['source'], 'full_infinite_source_tail_byte_exact')
    ck(len(errors) == 20, 'complete_twenty_component_error_bank')
    # No half-weight is applied: this extends only the current odd bank.
    finite = arb(old['finite_grid'])+total
    ck(finite.rad() >= arb(old['raw_finite_radius']), 'actual_inherited_finite_radius_not_replaced_by_raw')
    analytic = sum((arb(x).upper() for x in errors.values()), arb(0))
    serialized_finite = st(finite)
    complete = arb(serialized_finite)+arb(0, analytic.upper())
    serialized_complete = st(complete)
    source = (arb(serialized_finite)+arb(0, analytic.upper())).union(arb(serialized_complete))
    ck(arb(old['complete_source']).contains(source), 'strictly_refined_new_source_nested_in_obsolete_source')
    return {'input_sha256': FIXED, 'old_source_sha256': OLD,
        'K_bits': 488, 'B_bits': 504, 'h': '1/360', 'first_j': -121344, 'last_j': -120626,
        'new_signed_nodes': 360, 'node_values': values, 'signed_extension': st(total),
        'finite_grid': serialized_finite, 'raw_finite_radius': st(finite.rad()),
        'error_components': errors, 'analytic_radius': st(analytic),
        'complete_source': serialized_complete, 'new_complete_left_tail': st(sum((arb(v) for v in new_tails.values()),arb(0))),
        'new_coset_tails':new_tails, 'signed_coset_extensions':{str(k):st(v) for k,v in coset_totals.items()},
        'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
        'adaptive_n_tail_radius': '0', 'owner_r648_artifacts_read': False,
        'old_coarse_complete_source_unioned_into_fine': False,
        'full_infinite_source_tail_retained': True}


def physical(src):
    ctx.prec = 60000
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
             'r611/native_child.json', 'r646/eighteen_integral_return.json')
    inp, sm, sup, native, prior = map(read, paths)
    c0 = native['centers'][-1]
    q, q0 = int(c0['q']), int(c0['qprev'])
    u0 = int(Q(*map(int, c0['r']))*q)
    u1 = (u0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    d7, p7 = 5784*q+1189*q0, 5784*u0+1189*u1
    d8, p8 = 16885*q+3471*q0, 16885*u0+3471*u1
    phys = lambda j: Q(p8*j+p7, d8*j+d7)
    A8 = lambda j: (181+470*H)*j+62+161*H
    tt = lambda j: Q(470*j+161, A8(j))
    jp = Q(21, 10)
    D, p, inv = 21*d8+10*d7, 21*p8+10*p7, 19*d8+9*d7
    parent = Q(p, D)
    ck(u1*q-u0*q0 == 1 and p8*d7-p7*d8 == -1,
       'literal_negative_physical_chart')
    ck(parent == phys(jp) == Q(412425*u0+84781*u1, 412425*q+84781*q0),
       'same_native_parent_X_84781_over_412425')
    ck(p*inv % D == 1, 'original_parent_actual_modular_inverse')
    digits = len(str(D)), len(str(((1000*parent+1)/(2001*parent+2)).denominator))
    ck(digits == (1461, 4096), 'both_original_full_physical_denominators')
    for eps in (Q(-3, 10000), Q(-1, 10000), Q(1, 10000), Q(3, 10000)):
        ss = D*D*(phys(jp+eps)-parent)
        ck(ss == -100*eps/(1+Q(10*d8, D)*eps), 'exact_parent_displacement_both_sides')
        ck(Q(inv, D)+1/ss == Q(9, 10)-1/(100*eps), 'original_reciprocity_phase_both_sides')
    for k in range(1, 21):
        lo, hi = Q(21, 10)-Q(k, 10**5), Q(21, 10)+Q(k, 10**5)
        gap = phys(lo)-phys(hi)
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(gap > 0 and hi-lo == gap*(d8*lo+d7)*(d8*hi+d7),
           'same_original_negative_orientation_gap_full_denominators')
        ck(tt(lo)-tt(hi) == B*B*gap,
           'same_original_positive_t_gap')
        ck(Q(1, 2) <= N*gap < 1, 'literal_N_ceil_inverse_twice_physical_gap')
        ck(B*A8(lo) == d8*lo+d7 and B*A8(hi) == d8*hi+d7,
           'actual_full_A8_denominators')
    Y = arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y > 4 and 2/Y < arb(1)/2, 'original_window_implies_universal_N_domain')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(sm['smooth_floor_places'] == 4037, 'full_original_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(x).upper() for x in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(x).upper() for x in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx = ab(x-yc)
        transport = abs(dx)*(arb(31)/2-abs(dx).log())
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'unchanged_original_fixed_T0_window')
        return smooth-source+Y*dx+arb(0, green)+arb(0, transport.upper())
    value, fa = level(parent), level(Q(5*u0+u1, B))
    qp = 4*q+q0
    E2 = 2*(2+arb(qp).log()+5/Y)/arb(qp)**2+8/arb(qp)**3+2/arb(qp)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t: (161-ab(62+161*H)*t)/(ab(181+470*H)*t-470)
    jl, ju = inverse(thi), inverse(tlo)
    ck(ab(Q(prior['safe_J_band'][0])) < jl < ju < ab(Q(prior['safe_J_band'][1])),
       'both_original_root_J_band_inside_inherited_outward_band')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    U = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    K = -2*arb(D).log()+c+arb(2).log()+delta+1
    window = U+(2*arb(D)).log()-(U+K).log()
    ck(delta < arb(1)/4 and U+K > 1, 'complete_original_parent_straddle_domain')
    sign = 1 if value > 0 else -1 if value < 0 else 0
    if sign > 0:
        ck(jl > ab(jp), 'positive_level_lower_physical_side_higher_J_side')
    if sign < 0:
        ck(ju < ab(jp), 'negative_level_upper_physical_side_lower_J_side')
    negative = -(-value).log() if sign < 0 else None
    return {'supplier_sha256': {path: sha(ROOT/path) for path in paths},
        'same_T0_parent_level_bounds': [st(value.lower(), 160), st(value.upper(), 160)],
        'actual_J_band': [st(jl.lower(), 160), st(ju.upper(), 160)],
        'parent_J': '21/10', 'parent_native_w': '84781/412425',
        'parent_physical_denominator_digits': digits[0], 'parent_H_denominator_digits': digits[1],
        'parent_sign': sign, 'parent_level_contains_zero': value.contains(0),
        'parent_straddle_log_window_lower': st(window.lower(), 160),
        'parent_negative_log_inverse': st(negative, 160) if negative is not None else None,
        'parent_endpoint_excluded': sign != 0,
        'parent_straddle_excluded': sign > 0 or bool(negative is not None and negative < window),
        'inherited_gap_log_lower': prior['necessary_gap_log_lower'],
        'original_pair_excluded': False, 'physical_realization_verified': False,
        'Lean_acceptance_claimed': False, 'verified_metric_delta': 0}


if __name__ == '__main__':
    start = time.perf_counter()
    supporting_small()
    out = acquire()
    out.update(physical(out))
    out.update(program_sha256=sha(Path(__file__)), assertions=dict(COUNT),
               total_assertions=sum(COUNT.values()), seconds=time.perf_counter()-start)
    target = HERE/'independent_extension.json'
    target.write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({key: out[key] for key in ('new_signed_nodes', 'signed_extension',
        'new_complete_left_tail', 'same_T0_parent_level_bounds', 'actual_J_band',
        'parent_sign', 'parent_endpoint_excluded', 'parent_straddle_excluded',
        'total_assertions', 'seconds')}, indent=2), flush=True)
