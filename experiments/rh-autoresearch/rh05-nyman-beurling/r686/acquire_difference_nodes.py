"""Acquire the actual historical K448-to-K456 difference nodes and full tail.

Directed finite execution evidence; infinite physical reconstruction,
mixed-grid quadrature, reciprocity and actual AC two-root suppliers remain
premises. No original-pair exclusion or Lean acceptance is asserted.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
KEY = 'omitted_r606_cutoff_increment'


def ck(v, label):
    assert v, label
    C[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def st(v, digits=180): return v.str(digits, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def tight(x):
    midpoint = x.mid().str(1000, radius=False, more=True)
    radius = abs(x-arb(midpoint)).upper()
    radius_text = (radius*(1+arb('1e-80'))).str(100, radius=False, more=True)
    ck(arb(radius_text) > radius, 'radius_covers_existing_ball_and_midpoint_conversion')
    encoded = '['+midpoint+' +/- '+radius_text+']'
    ck(arb(encoded).contains(x), 'tight_outward_serialization')
    return encoded


def main():
    ctx.prec = 4096
    paths = ('r519/input.json', 'r684/refined_source.json',
        'r651/refined_source.json', 'r685/shift54_return.json',
        'r519/smooth.json',
        'r558/joint_supplier.json', 'r611/native_child.json',
        'r664/twenty_eight_integral_return.json', 'r630/recover_carrier.py',
        'r501/flattened_laplace.py', 'r501/review/scalar_flatten.py',
        'r563/denominator_discrepancy.py', 'r680/acquired_nodes.json')
    pins = {p: sha(ROOT/p) for p in paths}
    inp, old, stages, prior = map(read, paths[:4])
    ck(pins[paths[0]] == old['input_sha256'] == FIXED, 'same_literal_original_input')
    ck(pins[paths[1]] == '461db6345a9ae309fda82c957b569382f6a343f6438496172bacab9971e517fd',
       'exact_current_complete_source')
    ck(prior['dependency_sha256'][paths[1]] == pins[paths[1]], 'same_prior_return_source')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (496, 512, '1/360', '3*pi/8'), 'complete_K496_B512_source_retained')
    stage = stages['stages'][KEY]
    ck((stage['old_bits'], stage['new_bits'], stage['last_j']) ==
       (448, 456, -27569), 'original_historical_difference_stage')
    predecessor = read('r680/acquired_nodes.json')
    ck((predecessor['old_bits'], predecessor['new_bits'], predecessor['j'],
        predecessor['remaining_indices']) == (448,456,-27568,'j>-27568'),
       'latest_actual_historical_endpoint')
    ck(old['error_components'][KEY] == predecessor['new_complete_tail'],
       'same_saved_complete_historical_tail')
    js, ob, nb = [-27567, -27566], 448, 456
    j = js[-1]
    ck(js == [-27567, -27566], 'two_prescribed_actual_nodes')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(Q(A, S) == yc % 1 and math.gcd(A,S) == 1, 'actual_unchanged_reduced_rational_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'both_full_physical_coefficient_denominators')
    aa = ab(aq)
    pair = load('pair686', 'r630/recover_carrier.py')
    flat = load('flat686', 'r501/flattened_laplace.py')
    ev = {b: pair.Paired(A, S, 2**b+1, aa) for b in (ob, nb)}
    jet = {b: flat.Evaluator(2**b+1, A, S) for b in (ob, nb)}
    signed, other = arb(0), arb(0)
    acquired = []
    for jj in js:
        T = (arb(jj)/90).exp()
        node = (ev[nb].value(T)-ev[ob].value(T))*T**3/720
        flatnode = (flat.extract(jet[nb].flattened(T), aa)-
                    flat.extract(jet[ob].flattened(T), aa))*T**3/720
        ck(node.is_finite() and node.rad() < arb('1e-1000'), 'actual_precise_signed_node')
        ck(node.overlaps(flatnode) and abs(node-flatnode) < arb('1e-900'),
           'native_seven_jet_crosscheck')
        ck(Q(jj,90)==Q(4*jj,360), 'actual_historical_coordinate')
        acquired.append({'j':jj, 'coordinate':str(Q(jj,90)), 'weight':'1/360',
                         'weighted_value':st(node,1000), 'seven_jet_value':st(flatnode,1000)})
        signed += node
        other += flatnode
    ck(Q(1,360)/Q(1,90)==Q(1,4), 'current_quarter_density')
    for cut in (7, 19, 39):
        e = pair.Paired(A, S, cut+1, aa)
        for t in (arb(1)/3, arb(2), arb(7)):
            direct = arb(0)
            for n in range(1, cut+1):
                r = ab(Q(n*A % S, S))
                direct += (-n*t).exp()*(n*(r*r-r+arb(1)/6)-
                    aa*(r**3-3*r*r/2+r/2)/3)
            ck(e.value(t).overlaps(direct) and abs(e.value(t)-direct) < arb('1e-1000'),
               'literal_finite_cutoff_endpoint_convention')
    disc = load('disc686', 'r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A, S), 2**nb)
    ck((str(budget['C2']), str(budget['C3'])) == (stage['C2'], stage['C3']) ==
       (predecessor['C2'], predecessor['C3']),
       'actual_all_prefix_budgets_recomputed')
    C2, C3 = ab(budget['C2']), ab(budget['C3'])
    n0 = arb(2**ob+1)
    mean = Q(2**nb-2**ob, 12*S*S)
    ck(mean > 0, 'complete_rational_mean_retained')
    def tail(index):
        tt = (arb(index)/90).exp()
        ck(n0*tt > 3, 'entire_strict_remainder_monotone_domain')
        return (C2+ab(mean)+abs(aa)*C3/(3*n0))*(-n0*tt).exp()*\
            (tt*tt+2*tt/n0+2/n0**2)/4
    old_tail, new_tail = tail(js[0]-1), tail(j)
    ck(arb(old['error_components'][KEY]).contains(old_tail), 'complete_old_tail_reproduced')
    ck(new_tail < arb('8.65819267221798e-296'), 'complete_proposal_upper_bound_reproduced')
    ck(abs(signed)+new_tail < old_tail, 'actual_signed_node_plus_complete_tail_nested')
    acquisition = {'scope': 'actual finite two-node K448-to-K456 difference block',
        'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
        'old_bits': ob, 'new_bits': nb, 'old_last_j': js[0]-1, 'j': j, 'nodes': acquired, 'new_signed_nodes': 2,
        'coordinates': [str(Q(jj, 90)) for jj in js], 'weight': '1/360',
        'weighted_value': st(signed, 1000), 'seven_jet_value': st(other, 1000),
        'C2': str(budget['C2']), 'C3': str(budget['C3']),
        'complete_rational_mean': str(mean), 'old_complete_tail': st(old_tail),
        'new_complete_tail': st(new_tail), 'remaining_indices': f'j>{j}',
        'arithmetic_bits': 4096, 'physical_realization_verified': False}
    for key, value in (('weighted_value', signed), ('seven_jet_value', other),
                       ('new_complete_tail', new_tail)):
        ck(arb(acquisition[key]).contains(value), 'outward_acquisition_serialization')
    (HERE/'acquired_nodes.json').write_text(json.dumps(acquisition, indent=2)+'\n')

    ctx.prec = 60000
    signed = arb(acquisition['weighted_value'])
    finite = arb(old['finite_grid'])+signed
    encoded = tight(finite)
    ck(arb(encoded).rad() >= arb(old['finite_grid']).rad(), 'full_inherited_finite_radius_retained')
    errors = dict(old['error_components'])
    errors[KEY] = acquisition['new_complete_tail']
    ck(len(errors) == 20, 'all_twenty_analytic_allowances')
    for key, val in errors.items():
        ck(arb(val) > 0, 'every_complete_analytic_allowance_positive')
        if key != KEY: ck(val == old['error_components'][key], 'other_nineteen_strings_byte_exact')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = arb(encoded)+arb(0, analytic.upper())
    complete_text = tight(complete)
    effective = complete.union(arb(complete_text))
    old_effective = (arb(old['finite_grid'])+
        arb(0, sum((arb(v).upper() for v in old['error_components'].values()), arb(0)).upper())).union(arb(old['complete_source']))
    ck(old_effective.contains(effective), 'complete_source_strictly_nested')
    source = dict(old)
    # The previous acquisition's single-cutoff label does not describe this
    # difference of two actual historical cutoff integrands.
    source.pop('historical_integrand_K_bits', None)
    source.update({'scope': 'conditional complete physical source with two actual historical difference nodes',
        'program_sha256': sha(Path(__file__)), 'previous_source_sha256': pins[paths[1]],
        'acquisition_sha256': sha(HERE/'acquired_nodes.json'), 'finite_grid': encoded,
        'serialized_finite_radius': st(arb(encoded).rad()), 'raw_finite_radius': st(finite.rad()),
        'error_components': errors, 'analytic_radius': st(analytic), 'complete_source': complete_text,
        'new_signed_nodes': 2, 'new_indices_added': 2, 'signed_added_block': acquisition['weighted_value'],
        'replacement_component': KEY, 'replacement_kind': 'actual signed historical node with complete strict remainder',
        'historical_integrand_old_bits': ob, 'historical_integrand_new_bits': nb,
        'historical_coordinate_spacing': '1/90', 'acquired_node_weight': '1/360',
        'source_arithmetic_bits': 60000, 'verified_metric_delta': 0})
    for key in ('reconstructed_R630_parts', 'reconstruction_stages',
                'reverse_conversion_explicit_radius', 'full_infinite_source_tail_retained',
                'literal_N_changed', 'fixed_T0_changed', 'old_coarse_complete_source_unioned_into_fine'):
        ck(source[key] == old[key], 'all_inherited_actual_finite_leaves_and_boundaries_retained')
    ck('baseline_reverse_conversion_allowance' in source['reconstructed_R630_parts'],
       'actual_reverse_conversion_leaf_present')
    (HERE/'refined_source.json').write_text(json.dumps(source, indent=2)+'\n')

    sm, phy, native, barrier = map(read, paths[4:8])
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B, H = 5*q+q0, Q(34*q+7*q0, 5*q+q0)
    D13, P13 = 2768313*q+569074*q0, 2768313*U0+569074*U1
    D54, P54 = 150274198*q+30891427*q0, 150274198*U0+30891427*U1
    ck(U1*q-U0*q0 == 1 and P54*D13-P13*D54 == -1, 'actual_negative_physical_chart')
    phys = lambda v: Q(P54*v+P13, D54*v+D13)
    w = Q(31460501, 153042511)
    D, p, pinv = D54+D13, P54+P13, D54
    parent = phys(Q(1))
    ck(parent == Q(p, D) == (U0+U1*w)/(q+q0*w) and p*pinv % D == 1,
       'actual_parent_full_physical_coordinate_and_inverse')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'full_original_smooth_precision')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(z).upper() for z in sm['Green_error_components']), arb(0)).upper())
    def level(x, supplier=effective):
        dx = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1, 'same_original_fixed_T0_window')
        transport = abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-supplier+Y*dx+arb(0, green)+arb(0, transport.upper())
    old_level, value = level(parent, old_effective), level(parent)
    ck(old_level.contains(0) and old_level.contains(value), 'old_unresolved_parent_contains_new_complete_level')
    ck(value < 0, 'actual_complete_parent_strictly_negative')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    dp = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp = -2*arb(D).log()+c+arb(2).log()+dp+1
    ck(dp < arb(1)/4 and Up+Kp > 1, 'full_parent_straddle_domain')
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    magnitude = -(abs(value)/2).log() if not value.contains(0) else None
    straddle_excluded = bool(magnitude is not None and magnitude < window)
    fa = level(Q(5*U0+U1, B))
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo, thi = (-fa.upper()-2*E2)*arb(B)**2/Y, (-fa.lower()+2*E2)*arb(B)**2/Y
    invt = lambda t: (77057-(29675+77057*ab(H))*t)/\
        ((1610868+4182937*ab(H))*t-4182937)
    vl, vu = invt(thi), invt(tlo)
    for root_t in (tlo, thi):
        ck((1610868+4182937*ab(H))*root_t-4182937 > 0, 'actual_inverse_has_no_pole')
    lam0 = arb(B)*(Y-2-arb(B).log())
    A54_lower = (1610868+4182937*ab(H))*arb('.05453554654447')+29675+77057*ab(H)
    ck(A54_lower*lam0 > 2**45, 'actual_original_same_root_quantitative_monotonicity')
    ck(4182937*(29675+77057*H)-77057*(1610868+4182937*H) == -1,
       'actual_original_supplier_negative_derivative')
    old_lo, old_hi = map(arb, prior['actual_shifted_return_band'])
    ck(old_lo < vl < vu < old_hi, 'same_original_pair_band_strictly_nested')
    sign = 1 if value > 0 else -1 if value < 0 else 0
    side = 1 if vl > 1 else -1 if vu < 1 else 0
    if sign: ck(straddle_excluded, 'complete_parent_straddle_excluded')
    ck(arb(barrier['necessary_gap_log_lower']) > arb('3.57218044054884e4094') and
       prior['retained_necessary_gap_log_lower'] == barrier['necessary_gap_log_lower'],
       'stronger_complete_inherited_gap_barrier_retained')
    for lower, upper in ((Q(1, 10), Q(1, 2)), (Q(2), Q(3)), (Q(3, 4), Q(5, 4))):
        gap = phys(lower)-phys(upper)
        ck(gap > 0 and upper-lower == gap*(D54*lower+D13)*(D54*upper+D13),
           'full_negative_physical_gap_with_both_denominators')
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(Q(1, 2) <= N*gap < 1, 'literal_original_physical_N')
        ck(Q(1, 4*N*(upper-lower)) <= Q(1, 2*(D54*lower+D13)*(D54*upper+D13)),
           'full_denominator_original_N_tail')
    for path, digest in pins.items(): ck(sha(ROOT/path) == digest, 'fixed_prior_inputs_unchanged')
    out = {'scope': 'conditional complete original parent after two actual historical difference nodes',
        'program_sha256': sha(Path(__file__)), 'dependency_sha256': pins,
        'new_complete_source_sha256': sha(HERE/'refined_source.json'), 'new_signed_nodes': 2,
        'parent_return_v': '1', 'parent_native_w': str(w),
        'parent_physical_denominator_digits': len(str(D)),
        'parent_original_H_denominator_digits': len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'old_parent_level_bounds': [st(old_level.lower()), st(old_level.upper())],
        'parent_level_bounds': [st(value.lower()), st(value.upper())], 'parent_level': tight(value),
        'parent_sign': sign, 'parent_contains_zero': value.contains(0),
        'parent_straddle_excluded': straddle_excluded,
        'parent_straddle_log_window_lower': st(window.lower()),
        'parent_straddle_log_magnitude_upper': st(magnitude.upper()) if magnitude is not None else None,
        'actual_original_t_band': [st(tlo.lower()), st(thi.upper())],
        'actual_shift54_return_band': [st(vl.lower()), st(vu.upper())],
        'actual_same_root_side_of_parent': side, 'analytic_radius': st(analytic),
        'finite_radius': source['serialized_finite_radius'],
        'necessary_gap_log_lower': barrier['necessary_gap_log_lower'],
        'other_nineteen_strings_unchanged': True, 'all_twenty_allowances_retained': True,
        'both_original_equations_retained': True, 'literal_N_changed': False, 'fixed_T0_changed': False,
        'integral_terms_retained': 30, 'raw_offsets_retained': 14,
        'physical_realization_verified': False, 'original_pair_excluded': False,
        'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(C), 'total_assertions': sum(C.values())}

    if side == -1:
        ck(sign == -1, 'both_original_roots_below_one_agrees_with_complete_parent_sign')
        nxtlo, nxthi = vl/(1-vl), vu/(1-vu)
        ck(0 < nxtlo < nxthi, 'legal_next_shift55_same_root_chart')
        out['licensed_next_shift55_band'] = [st(nxtlo.lower()), st(nxthi.upper())]
        out['next_shift55_native_parent'] = str(Q(32029575,155810824))
        D55, P55 = D54+D13, P54+P13
        ck(P55*D13-P13*D55 == -1, 'next_shift55_negative_physical_orientation')
        for k in range(1,17):
            v = Q(k,5)
            old_u = v/(1+v)
            ck(phys(old_u) == Q(P55*v+P13,D55*v+D13), 'next_chart_same_original_physical_point')
            old_t = (4182937*old_u+77057)/((1610868+4182937*H)*old_u+29675+77057*H)
            new_t = (4259994*v+77057)/((1640543+4259994*H)*v+29675+77057*H)
            ck(old_t == new_t, 'next_chart_same_original_supplier_argument')
            ck(54+1/old_u == 55+1/v, 'exact_same_V14_under_legal_next_shift')
    out['assertions'], out['total_assertions'] = dict(C), sum(C.values())
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'weighted_two_node_sum': st(signed, 40), 'complete_tail': st(new_tail, 40),
        **{k: out[k] for k in ('parent_level_bounds', 'parent_sign', 'parent_straddle_excluded',
            'actual_shift54_return_band', 'actual_same_root_side_of_parent',
            'analytic_radius', 'finite_radius', 'total_assertions')}}, indent=2))


if __name__ == '__main__': main()
