"""Acquire one historical K488 node with a complete remaining half-line.

Directed finite execution evidence. The infinite physical representation,
mixed-grid quadrature and actual two-root suppliers remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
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
C = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(v, label):
    assert v, label
    C[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def st(v, n=180): return v.str(n, more=True)
def ab(v):
    v = Q(v)
    return arb(v.numerator) / v.denominator

def main():
    ctx.prec = 4096
    inp = read('r519/input.json')
    old = read('r663/refined_source.json')
    origin = read('r663/acquired_node.json')
    previous = read('r664/twenty_eight_integral_return.json')
    ck(sha(ROOT / 'r519/input.json') == old['input_sha256'] == FIXED,
       'literal_original_input')
    ck(previous['dependency_sha256']['r663/refined_source.json'] ==
       sha(ROOT / 'r663/refined_source.json'), 'same_complete_physical_source')
    ck(origin['K_bits'] == 488 and origin['j'] == 2353,
       'actual_historical_integrand_and_boundary')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (496, 512, '1/360', '3*pi/8'), 'whole_source_K496_B512_retained')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(Q(A, S) == yc % 1, 'literal_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))) and abs(aq) < Q(3, 2),
       'both_full_moving_denominators')
    spec = spec_from_file_location('paired_r665', ROOT / 'r630/recover_carrier.py')
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    ev = mod.Paired(A, S, 2**488+1, ab(aq))
    j = 2355
    T = (arb(j)/360).exp()
    z = (-T).exp()
    node = T**3*ev.value(T)/2
    direct = arb(0)
    for n in range(1, 5):
        r = ab(Q(n*A % S, S))
        b2 = r*r-r+arb(1)/6
        b3 = r**3-3*r*r/2+r/2
        direct += z**n*(n*b2-ab(aq)*b3/3)*T**3/2
    finite_remainder = 5*T**3*z**5*(5-4*z)/(48*(1-z)**2)
    ck((direct+arb(0, finite_remainder.upper())).contains(node),
       'literal_first_four_terms_with_entire_finite_remainder')
    ck(node.is_finite() and node.rad() < arb('1e-1450'), 'precise_actual_signed_node')
    signed = node/360
    ck(T > 3 and 3-T-2*T/(T.exp()-1) < 0,
       'monotone_entire_remaining_half_line')
    tail = 5*z*(T*T+2*T+2)/(96*(1-z)**2)
    Tprior = (arb(2353)/360).exp()
    zp = (-Tprior).exp()
    old_tail = 5*zp*(Tprior*Tprior+2*Tprior+2)/(96*(1-zp)**2)
    ck(arb(old['error_components']['second_odd_right']).contains(old_tail),
       'saved_complete_old_half_line')
    ck(abs(signed)+tail < old_tail, 'signed_node_and_all_remaining_tail_nested')
    ck(Q(1, 360)/Q(2, 360) == Q(1, 2), 'literal_coset_density')
    ck(j == origin['j']+2 and j % 2 == 1,
       'first_previously_omitted_node_no_overlap')
    acquisition = {
        'scope': 'one actual historical finite K488 node',
        'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
        'paired_evaluator_sha256': sha(ROOT/'r630/recover_carrier.py'),
        'paired_scalar_source_sha256': sha(ROOT/'r501/review/scalar_flatten.py'),
        'K_bits': 488, 'j': j, 'coordinate': '2355/360', 'weight': '1/360',
        'unweighted_value': st(node, 1000), 'weighted_value': st(signed, 1000),
        'finite_first_four_term_remainder': st(finite_remainder),
        'new_complete_half_line': st(tail), 'remaining_indices': '2357,2359,...',
        'arithmetic_bits': 4096, 'physical_realization_verified': False}
    for key, val in (('unweighted_value', node), ('weighted_value', signed),
                     ('new_complete_half_line', tail)):
        ck(arb(acquisition[key]).contains(val), 'outward_acquisition_serialization')
    (HERE/'acquired_node.json').write_text(json.dumps(acquisition, indent=2)+'\n')

    ctx.prec = 60000
    finite = arb(old['finite_grid'])+arb(acquisition['weighted_value'])
    encoded = st(finite, 1000)
    ck(arb(encoded).contains(finite), 'complete_finite_outward_serialization')
    errors = dict(old['error_components'])
    errors['second_odd_right'] = acquisition['new_complete_half_line']
    ck(len(errors) == 20, 'all_twenty_analytic_allowances')
    for key, val in errors.items():
        ck(arb(val) > 0, 'each_full_analytic_allowance_positive')
        if key != 'second_odd_right':
            ck(val == old['error_components'][key], 'other_nineteen_strings_byte_exact')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = arb(encoded)+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_source_nested')
    retained = ('input_sha256', 'K_bits', 'B_bits', 'h', 'strip_half_width',
        'reconstructed_R630_parts', 'reconstruction_stages',
        'reverse_conversion_explicit_radius', 'old_coarse_complete_source_unioned_into_fine',
        'full_infinite_source_tail_retained', 'fixed_T0_changed', 'literal_N_changed',
        'physical_realization_verified', 'original_pair_excluded', 'Lean_acceptance_claimed')
    source = {k: old[k] for k in retained}
    source.update({
        'scope': 'conditional complete source after one signed historical K488 node',
        'program_sha256': sha(Path(__file__)),
        'previous_source_sha256': sha(ROOT/'r663/refined_source.json'),
        'acquisition_sha256': sha(HERE/'acquired_node.json'),
        'finite_grid': encoded, 'serialized_finite_radius': st(arb(encoded).rad()),
        'raw_finite_radius': st(finite.rad()), 'error_components': errors,
        'analytic_radius': st(analytic), 'complete_source': st(complete, 1000),
        'new_indices_added': 1, 'new_signed_nodes': 1,
        'signed_added_block': acquisition['weighted_value'],
        'replacement_component': 'second_odd_right',
        'historical_integrand_K_bits': 488, 'historical_coordinate_spacing': '1/360',
        'acquired_node_weight': '1/360', 'node_arithmetic_bits': 4096,
        'source_arithmetic_bits': 60000, 'verified_metric_delta': 0})
    ck(source['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'],
       'full_reverse_conversion_uncertainty_retained')
    ck(source['reconstructed_R630_parts'] == old['reconstructed_R630_parts'],
       'precise_R593_R595_R596_and_all_finite_leaves_retained')
    (HERE/'refined_source.json').write_text(json.dumps(source, indent=2)+'\n')

    sm, phy, native = [read(p) for p in
        ('r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json')]
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    ck(U1*q-U0*q0 == 1, 'original_unimodular_chart')
    D11, P11 = 412425*q+84781*q0, 412425*U0+84781*U1
    D12, P12 = 785296*q+161431*q0, 785296*U0+161431*U1
    D13, P13 = 3*D12+D11, 3*P12+P11
    vp = Q(36)
    w = Q(20648095, 100444564)
    D, p = 36*D13+D12, 36*P13+P12
    parent = Q(p, D)
    inv = D-D13
    ck(parent == (U0+U1*w)/(q+q0*w) and p*inv % D == 1,
       'actual_parent_full_denominator_and_inverse')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'original_absolute_precision_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    effective = complete.union(arb(source['complete_source']))
    def level(x):
        dx = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'actual_original_fixed_T0_transport_window')
        return smooth-effective+Y*dx+arb(0, green)+\
            arb(0, (abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    value = level(parent)
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp = -2*arb(D).log()+c+arb(2).log()+delta+1
    ck(delta < arb(1)/4 and Up+Kp > 1, 'full_parent_straddle_domain')
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    log_magnitude = -(abs(value)/2).log() if not value.contains(0) else None
    excluded = bool(log_magnitude is not None and log_magnitude < window)
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    fa = level(Q(5*U0+U1, B))
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse_t = lambda t: (21859-(8418+21859*ab(H))*t)/((29675+77057*ab(H))*t-77057)
    vl, vu = inverse_t(tlo), inverse_t(thi)
    ck(arb('35.92986030148792') < vl < vu < arb('221.046919550555'),
       'both_original_roots_in_prior_actual_band')
    side = 1 if vl > ab(vp) else -1 if vu < ab(vp) else 0
    ck(77057*8418-21859*29675 == 1, 'positive_current_t_orientation')
    old_effective = (arb(old['finite_grid'])+
        arb(0, sum((arb(v).upper() for v in old['error_components'].values()), arb(0)).upper())).union(arb(old['complete_source']))
    dx = ab(parent-yc)
    old_value = smooth-old_effective+Y*dx+arb(0, green)+\
        arb(0, (abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    ck(old_value.contains(value), 'full_parent_interval_nested')
    ck(arb(previous['necessary_gap_log_lower']) > arb('3.57218044054884e4094'),
       'full_inherited_gap_barrier_retained')
    out = {
        'scope': 'conditional original-parent test after one actual signed node',
        'program_sha256': sha(Path(__file__)),
        'dependency_sha256': {p: sha(ROOT/p) for p in (
            'r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
            'r611/native_child.json', 'r663/refined_source.json',
            'r663/acquired_node.json', 'r664/twenty_eight_integral_return.json',
            'r630/recover_carrier.py', 'r501/review/scalar_flatten.py')},
        'new_complete_source_sha256': sha(HERE/'refined_source.json'),
        'new_signed_nodes': 1, 'parent_V14': str(vp), 'parent_native_w': str(w),
        'actual_same_root_side_of_parent': side,
        'parent_level_bounds': [st(value.lower()), st(value.upper())],
        'parent_level': st(value, 1000), 'parent_contains_zero': value.contains(0),
        'parent_sign': 1 if value > 0 else -1 if value < 0 else 0,
        'parent_straddle_excluded': excluded,
        'parent_straddle_log_window_lower': st(window.lower()),
        'parent_straddle_log_magnitude_upper': st(log_magnitude.upper()) if log_magnitude is not None else None,
        'actual_V14_band': [st(vl.lower()), st(vu.upper())],
        'parent_physical_denominator_digits': len(str(D)),
        'parent_original_H_denominator_digits': len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'analytic_radius': st(analytic), 'finite_radius': source['serialized_finite_radius'],
        'necessary_gap_log_lower': previous['necessary_gap_log_lower'],
        'other_nineteen_strings_unchanged': True, 'all_twenty_allowances_retained': True,
        'both_original_equations_retained': True, 'literal_N_changed': False,
        'fixed_T0_changed': False, 'physical_realization_verified': False,
        'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
        'verified_metric_delta': 0, 'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in (
        'parent_level_bounds', 'parent_sign', 'parent_straddle_excluded', 'actual_V14_band',
        'actual_same_root_side_of_parent',
        'analytic_radius', 'finite_radius', 'total_assertions')}, indent=2))

if __name__ == '__main__': main()
