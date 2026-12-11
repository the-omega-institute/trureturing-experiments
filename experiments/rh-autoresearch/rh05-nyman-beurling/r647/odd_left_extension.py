"""Literal K488 odd-left acquisition and unchanged physical-parent test.

Requires Python3.12 and python-flint. Infinite reconstruction, original-pair
exclusion and Lean acceptance are not established by the finite checks.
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
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
SOURCE = '63c274da9770d648a4a6d8c5d0b4d09d1d66d882fbfcf3f5448b5e755f5f69bd'
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads((ROOT/path).read_text())
def ab(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator

def st(value, digits=650): return value.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r645/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'literal_original_physical_input')
    ck(sha(ROOT/'r645/refined_source.json') == SOURCE, 'exact_inherited_source')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (488, 504, '1/360', '3*pi/8'), 'unchanged_cutoffs_spacing_strip')
    A, S = int(inp['A']), int(inp['S'])
    aa = ab(Q(int(inp['a_num']), int(inp['a_den'])))
    evaluator = load('paired_r647', 'r630/recover_carrier.py').Paired(A, S, 2**488+1, aa)
    first, last = -121343, -120625
    nodes, total = [], arb(0)
    for j in range(first, last+1, 2):
        t = (arb(j)/360).exp()
        ck(j % 2 == 1 and j < old['first_odd_j'], 'actual_previously_omitted_odd_node')
        ck(0 < 2**488*t < 1024, 'literal_full_K_required_not_adaptively_truncated')
        value = evaluator.value(t)*t**3/720
        ck(value.is_finite() and value.rad() < arb('1e-600'), 'directed_finite_full_K_node')
        text = st(value)
        ck(arb(text).contains(value), 'each_serialized_node_retains_actual_radius')
        nodes.append({'j': j, 'full_K_weighted_value': text, 'finite_n_tail_radius': '0'})
        total += value
    ck(len(nodes) == 360 and last+2 == old['first_odd_j'], 'complete_360_node_extension')
    ck(arb(st(total)).contains(total), 'serialized_signed_block_encloses_actual_sum')
    budget = load('discrepancy_r647', 'r563/denominator_discrepancy.py').budget(Q(A, S), 2**488)
    C2, C3 = ab(budget['C2']), ab(budget['C3'])
    mu = arb(1)/(6*arb(S)**2)
    Ltail = lambda t: mu*t/2+C2*t*t/(2*arb(1).exp())+abs(aa)*C3*t**3/18
    tail = Ltail((arb(first)/360).exp())/2
    ck(arb(old['error_components']['second_odd_left']).contains(
        Ltail((arb(old['first_odd_j'])/360).exp())/2), 'original_complete_left_tail_recomputed')
    ck(tail < (-arb(2)).exp()*arb(old['error_components']['second_odd_left']),
       'complete_remaining_tail_reduced_by_two_log_units')
    errors = dict(old['error_components'])
    errors['second_odd_left'] = st(tail, 180)
    ck(len(errors) == 20, 'all_twenty_obligations_retained')
    for key, val in errors.items():
        ck(arb(val) > 0, 'every_analytic_debit_positive')
        if key != 'second_odd_left':
            ck(val == old['error_components'][key], 'other_nineteen_debits_byte_exact')
    ck(errors['source'] == old['error_components']['source'], 'full_infinite_source_tail_unchanged')
    finite = arb(old['finite_grid'])+total
    ck(finite.rad() >= arb(old['finite_grid']).rad(), 'actual_serialized_old_finite_radius_preserved')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'refined_source_contained_in_previous_complete_source')
    out = {'scope': 'conditional full-K odd-left acquisition; infinite physical realization unverified',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'previous_source_sha256': SOURCE,
           'dependency_sha256': {p: sha(ROOT/p) for p in ('r630/recover_carrier.py',
               'r501/review/scalar_flatten.py', 'r563/denominator_discrepancy.py')},
           'K_bits': 488, 'B_bits': 504, 'bits': 3072, 'h': '1/360', 'strip_half_width': '3*pi/8',
           'first_added_odd_j': first, 'last_added_odd_j': last, 'new_signed_nodes': len(nodes),
           'first_retained_odd_j': first, 'last_retained_odd_j': old['last_odd_j'],
           'added_nodes': nodes, 'signed_added_block': st(total),
           'finite_grid': st(finite), 'raw_finite_radius': st(finite.rad(), 160),
           'error_components': errors, 'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine': False,
           'full_infinite_source_tail_retained': True,
           'fixed_T0_changed': False, 'literal_N_changed': False,
           'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
           'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values()),
           'seconds': time.perf_counter()-start}
    for key in ('finite_grid', 'complete_source'):
        ck(arb(out[key]).contains(finite if key == 'finite_grid' else complete),
           'new_serialization_encloses_actual_complete_carrier')
    out['assertions'], out['total_assertions'] = dict(COUNTS), sum(COUNTS.values())
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_signed_nodes','signed_added_block','analytic_radius',
                                       'raw_finite_radius','total_assertions','seconds')}, indent=2), flush=True)
    return out


def consume(src):
    ctx.prec = 60000
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
             'r611/native_child.json', 'r646/eighteen_integral_return.json')
    inp, sm, phy, native, prior = [read(p) for p in paths]
    for path, digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/path) == digest, 'unchanged_complete_ninth_return_suppliers')
    ck(sha(ROOT/'r519/input.json') == FIXED == src['input_sha256'], 'unchanged_original_input')
    cell = native['centers'][-1]
    q, q0 = int(cell['q']), int(cell['qprev'])
    U0 = int(Q(*map(int, cell['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    D6, P6 = 5317*q+1093*q0, 5317*U0+1093*U1
    D7, P7 = 5784*q+1189*q0, 5784*U0+1189*U1
    D8, P8 = 2*D7+D6, 2*P7+P6
    phys = lambda j: (P8*j+P7)/(D8*j+D7)
    tf = lambda j: (470*j+161)/((181+470*H)*j+(62+161*H))
    D, p, inv = 21*D8+10*D7, 21*P8+10*P7, 19*D8+9*D7
    parent = Q(p, D)
    ck(U1*q-U0*q0 == 1 and P8*D7-P7*D8 == -1, 'literal_negative_physical_orientation')
    ck(parent == phys(Q(21,10)) == (U0+U1*Q(84781,412425))/(q+q0*Q(84781,412425)),
       'same_actual_parent_X_84781_over_412425')
    ck(p*inv % D == 1, 'literal_original_parent_modular_inverse')
    digits = len(str(D)), len(str(((1000*parent+1)/(2001*parent+2)).denominator))
    ck(digits == (1461,4096), 'full_physical_and_H_argument_denominators')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'original_4037_place_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx = ab(x-yc)
        transport = abs(dx)*(arb(31)/2-abs(dx).log())
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,'same_fixed_T0_original_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper())
    value, alpha = level(parent), Q(5*U0+U1,B)
    fa = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo, thi = (-fa.upper()-2*E2)*arb(B)**2/Y, (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t: (161-(62+161*ab(H))*t)/((181+470*ab(H))*t-470)
    jl, ju = inverse(thi), inverse(tlo)
    L, U = map(Q,prior['safe_J_band'])
    ck(ab(L) < jl < ju < ab(U), 'both_original_roots_retained_in_narrower_J_band')
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kp = -2*arb(D).log()+cc+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta < arb(1)/4 and Up+Kp > 1, 'complete_original_parent_straddle_domain')
    negative_log = -(-value).log() if value < 0 else None
    separated = not value.contains(0)
    straddle = bool(value > 0 or (negative_log is not None and negative_log < window))
    if value > 0:
        ck(jl > ab(Q(21,10)), 'positive_level_negative_orientation_keeps_upper_J_side')
    if value < 0:
        ck(ju < ab(Q(21,10)), 'negative_level_negative_orientation_keeps_lower_J_side')
    for side in (-1,1):
        for m in range(2,32):
            l = Q(21,10)+side*Q(m,10**5)
            u = l+Q(1,10**8)
            x, y = phys(u), phys(l)
            gap = y-x
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(gap > 0 and u-l == gap*(D8*l+D7)*(D8*u+D7), 'same_original_gap_full_denominators_both_sides')
            ck(Q(1,2) <= N*gap < 1, 'literal_original_N_ceil_inverse_twice_gap')
            ck(B*((181+470*H)*l+(62+161*H)) == D8*l+D7, 'complete_physical_denominator_identity')
            ck(tf(l)-tf(u) == B*B*gap, 'same_original_t_gap_negative_orientation')
            eps = l-Q(21,10)
            scaled = D**2*(phys(l)-parent)
            ck(scaled == -100*eps/(1+Q(10*D8,D)*eps), 'both_branches_exact_local_scale')
            ck(Q(inv,D)+1/scaled == Q(9,10)-1/(100*eps), 'both_branches_actual_reciprocity_phase')
    out = {'scope':'conditional same-fixed-T0 parent separation; original pair exclusion unproved',
           'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
           'input_sha256':FIXED,'supplier_sha256':{p:sha(ROOT/p) for p in paths},
           'same_T0_parent_level_bounds':[st(value.lower(),180),st(value.upper(),180)],
           'actual_J_band':[st(jl.lower(),180),st(ju.upper(),180)],
           'parent_J':'21/10','parent_native_w':'84781/412425',
           'parent_physical_denominator_digits':digits[0],'parent_H_denominator_digits':digits[1],
           'parent_straddle_log_window_lower':st(window.lower(),180),
           'negative_level_log_inverse':st(negative_log,180) if negative_log is not None else None,
           'parent_level_separated':separated,'parent_straddle_excluded':straddle,
           'parent_endpoint_root_excluded':separated,
           'inherited_gap_log_lower':prior['necessary_gap_log_lower'],
           'all_twenty_obligations_retained':True,'complete_integral_terms':18,'raw_offsets':8,
           'fixed_T0_changed':False,'literal_N_changed':False,'original_pair_excluded':False,
           'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
           'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('same_T0_parent_level_bounds','actual_J_band',
          'parent_level_separated','parent_straddle_excluded','total_assertions')},indent=2),flush=True)
    return out


if __name__ == '__main__':
    consume(acquire())
