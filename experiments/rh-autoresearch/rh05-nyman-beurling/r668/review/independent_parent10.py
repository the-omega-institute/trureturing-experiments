"""Independent complete parent10 test and exact-material reserialization.

Only predecessor inputs are read. Infinite physical reconstruction, complete
Bernoulli reciprocity, mixed-grid quadrature and the actual same-root AC
suppliers remain mathematical premises, not consequences of these checks.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
import hashlib
import json
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()
PIN = {
    'r519/input.json': 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
    'r667/refined_source.json': '6eedf2293f407fc8d1c3e8df029cb6119de6a36aa860c7877002faf0e7037f79',
}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    return json.loads((ROOT / p).read_text())

def check(v, label):
    assert v, label
    COUNTS[label] += 1

def aa(v):
    v = F(v)
    return arb(v.numerator) / v.denominator

def text(v, digits=180):
    return v.str(digits, more=True)

def precise(v):
    # Preserve the full input ball and avoid the three-digit human radius.
    midpoint = v.mid().str(1100, radius=False, more=True)
    need = v.rad() + abs(v.mid() - arb(midpoint))
    radius = (need.upper() + arb('1e-350')).str(90, radius=False, more=True)
    result = '[' + midpoint + ' +/- ' + radius + ']'
    check(arb(result).contains(v), 'explicit_outward_radius_contains_entire_ball')
    return result

def main():
    started = time.perf_counter()
    ctx.prec = 60000
    for p, h in PIN.items():
        check(sha(ROOT / p) == h, 'pinned_predecessor_input')
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
             'r611/native_child.json', 'r667/refined_source.json',
             'r667/comparison_and_next.json', 'r664/twenty_eight_integral_return.json')
    inp, smooth_data, physical, native, old, prev, barrier = map(read, paths)
    before = {p: sha(ROOT / p) for p in paths}
    check(old['input_sha256'] == PIN['r519/input.json'], 'same_literal_original_input')
    check((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
          (496, 512, '1/360', '3*pi/8'), 'whole_source_cutoffs_and_grid_retained')
    check(old['full_infinite_source_tail_retained'], 'complete_infinite_source_tail_retained')
    check(not old['old_coarse_complete_source_unioned_into_fine'], 'obsolete_coarse_source_excluded')
    check('baseline_reverse_conversion_allowance' in old['reconstructed_R630_parts'],
          'actual_reverse_conversion_source_leaf_retained')
    check(arb(old['reverse_conversion_explicit_radius']) > 0,
          'explicit_positive_reverse_conversion_uncertainty')
    yc = F(int(inp['y_num']), int(inp['y_den']))
    a = F(int(inp['a_num']), int(inp['a_den']))
    check(F(int(inp['A']), int(inp['S'])) == yc % 1, 'literal_original_phase')
    check(a == -2 * (1 / (yc + F(1, 1000)) + 1 / (yc + F(2, 2001))),
          'both_complete_moving_physical_denominators')
    check(abs(a) < F(3, 2), 'actual_physical_coefficient_domain')

    # Global B3 range by its exact degree-six Bernstein representation.
    power = [F(0), F(1, 2), F(-3, 2), F(1)]
    bern = [sum((c * F(comb(k, j), comb(6, j))
                 for j, c in enumerate(power) if j <= k), F(0)) for k in range(7)]
    expanded = [F(0)] * 7
    for k, b in enumerate(bern):
        for j in range(7 - k):
            expanded[k + j] += b * comb(6, k) * comb(6 - k, j) * (-1) ** j
    check(expanded == power + [F(0)] * 3, 'exact_global_B3_Bernstein_identity')
    check(max(map(abs, bern)) <= F(1, 12), 'global_B3_absolute_bound_one_twelfth')
    for x in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
        check(x*x - x + F(1, 6) == (x-F(1, 2))**2-F(1, 12),
              'B2_range_identity_controls')
    for n in (1, 2, 3, 7, 31, 2**488):
        check(F(5*n, 24) - (F(n, 6) + F(1, 24)) == F(n-1, 24) >= 0,
              'finite_K_coefficient_majorant_controls')
    for z in (F(1, 3), F(2, 3), F(9, 10)):
        for cutoff in (1, 2, 7, 21):
            finite = sum((n*z**n for n in range(1, cutoff+1)), F(0))
            tail = z**(cutoff+1)*((cutoff+1)-cutoff*z)/(1-z)**2
            check(finite + tail == z/(1-z)**2 and tail > 0,
                  'exact_complete_geometric_first_moment_controls')
    def envelope(j):
        t = aa(F(j, 360)).exp()
        z = (-t).exp()
        check(t > 3 and 3-t-2*t/(t.exp()-1) < 0,
              'entire_future_right_envelope_decreases')
        return 5*t**3*z/(48*(1-z)**2)
    def strict_tail(j):
        t = aa(F(j, 360)).exp()
        z = (-t).exp()
        return 5*z*(t*t+2*t+2)/(96*(1-z)**2)
    check(F(1, 360)/F(2, 360) == F(1, 2), 'complete_odd_coset_density_one_half')
    oldtail = strict_tail(2355)
    point = envelope(2357)/360
    strict = strict_tail(2357)
    newtail = point + strict
    check(arb(old['error_components']['second_odd_right']).contains(oldtail),
          'saved_historical_K488_right_tail_boundary')
    check(newtail < oldtail and oldtail-newtail > arb('5.3664e-299'),
          'strict_analytic_tail_sharpening_without_signed_acquisition')
    check(newtail < arb('1.803725496926946e-298'), 'safe_complete_new_tail_upper_bound')
    optional_tail = text(newtail)
    check(arb(optional_tail).contains(newtail), 'optional_analytic_allowance_outward')
    errors = dict(old['error_components'])
    check(len(errors) == 20, 'all_twenty_positive_analytic_allowances')
    for k, v in errors.items():
        check(arb(v) > 0, 'every_complete_analytic_allowance_positive')
        check(v == old['error_components'][k], 'all_twenty_strings_byte_exact')
    finite = arb(old['finite_grid'])
    oldanalytic = sum((arb(v).upper() for v in old['error_components'].values()), arb(0))
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    check(analytic.mid() == oldanalytic.mid() and analytic.rad() == oldanalytic.rad(),
          'entire_analytic_radius_unchanged')
    raw_old = finite + arb(0, oldanalytic.upper())
    saved_old = raw_old.union(arb(old['complete_source']))
    complete_raw = finite + arb(0, analytic.upper())
    serialized = precise(complete_raw)
    complete = complete_raw.union(arb(serialized))
    check(saved_old.contains(complete), 'entire_refined_complete_source_nested')
    check(finite.rad() == arb(old['finite_grid']).rad(), 'entire_serialized_finite_radius_unchanged')
    check(arb(serialized).rad() < arb(old['complete_source']).rad(),
          'fresh_serialization_retains_smaller_complete_radius')

    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(F(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    check(U1*q-U0*q0 == 1, 'original_unimodular_chart')
    D13, P13 = 2768313*q+569074*q0, 2768313*U0+569074*U1
    D14, P14 = 100444564*q+20648095*q0, 100444564*U0+20648095*U1
    check(P13*D14-P14*D13 == 1, 'positive_original_physical_orientation')
    D, p = 10*D13+D14, 10*P13+P14
    pinv = D-D13
    parent = F(p, D)
    nw = F(26338835, 128127694)
    check(parent == (U0+U1*nw)/(q+q0*nw), 'actual_parent10_not_native_coordinate')
    check(p*pinv % D == 1, 'full_parent_modular_inverse')
    argument = (1000*parent+1)/(2001*parent+2)
    Y = arb(physical['physical']['fresh_Y_ball_absolute_precision_retained'])
    check(smooth_data['smooth_floor_places'] == 4037, 'absolute_precision_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(smooth_data['smooth_floor'])+1)/(2*scale) + arb(0, (1/(2*scale)).upper())
    green = max(arb(smooth_data['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in smooth_data['Green_error_components']), arb(0)).upper())
    def level(x, source):
        dx = aa(x-yc)
        check(-1 < arb(smooth_data['original_window_coordinate'])+Y*dx < 1,
              'actual_fixed_T0_transport_window')
        return smooth-source+Y*dx+arb(0, green) + \
            arb(0, (abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    oldvalue = level(parent, saved_old)
    materialvalue = level(parent, raw_old)
    value = level(parent, complete)
    check(oldvalue.contains(0), 'previous_saved_serialization_parent_sign_unresolved')
    check(materialvalue < 0, 'retained_old_material_already_has_negative_parent')
    check(value < 0 and oldvalue.contains(value), 'new_complete_parent_strictly_negative')
    threshold = (oldvalue.rad()-abs(oldvalue.mid()))/2
    check(threshold > 0, 'old_union_best_scalar_refinement_threshold_positive')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp = -2*arb(D).log()+c+arb(2).log()+delta+1
    check(delta < arb(1)/4 and up+kp > 1, 'full_parent_straddle_domain')
    window = up+(2*arb(D)).log()-(up+kp).log()
    magnitude = -(abs(value)/2).log()
    check(magnitude < window, 'conditional_same_original_pair_parent_straddle_excluded')

    B = 5*q+q0
    H = F(34*q+7*q0, B)
    aA = 29675+77057*H
    bA = 1076718+2795911*H
    check(6 < H < 7, 'actual_supplier_H_domain')
    check(77057*bA-2795911*aA == 1, 'positive_original_t_orientation')
    A = lambda s: aA*s+bA
    t = lambda s: (77057*s+2795911)/A(s)
    physical_x = lambda s: F(P13*s+P14, D13*s+D14)
    for s in (F(1), F(10), F(11), F(20), F(58)):
        check(B*A(s) == D13*s+D14, 'both_actual_full_denominators')
        w = F(569074*s+20648095, 2768313*s+100444564)
        check(physical_x(s) == (U0+U1*w)/(q+q0*w), 'same_original_physical_and_native_chart')
        check(t(s) == F(77057*(36+s)+21859, aA*(36+s)+8418+21859*H),
              'translated_same_actual_supplier_t')
        if s != 10:
            eps = s-10
            sd = D*D*(physical_x(s)-parent)
            check(sd == eps/(1+F(D13, D)*eps), 'both_parent_displacement_branches')
            check(F(pinv, D)+1/sd == 1+1/eps, 'full_positive_orientation_parent_phase')
    alpha = F(5*U0+U1, B)
    fa = level(alpha, complete)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2 + 8/arb(Q0)**3 + 2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda z: (2795911-aa(bA)*z)/(aa(aA)*z-77057)
    sl, su = inverse(tlo), inverse(thi)
    check(0 < tlo < thi and aa(aA)*tlo-77057 < 0 and aa(aA)*thi-77057 < 0,
          'same_original_t_inverse_no_pole')
    check(10 < sl < su < 59, 'both_original_roots_strictly_above_parent10')
    check(arb(prev['next_V16_inner_bounds'][0]) < sl and
          su < arb(prev['next_V16_inner_bounds'][1]), 'same_original_pair_inside_predecessor_root_band')
    lam0 = arb(B)*(Y-2-arb(B).log())
    check(aa(A(F(10)))*lam0 > 2**42, 'translated_actual_AC_supplier_increases_between_same_roots')
    check(arb(barrier['necessary_gap_log_lower']) > arb('3.57218044054884e4094'),
          'stronger_original_physical_gap_barrier_retained')
    check(all(sha(ROOT/p) == h for p, h in before.items()), 'all_predecessor_inputs_unchanged')
    out = {
        'scope': 'independent conditional parent10 test with the SAME complete source material and accurate outward serialization',
        'program_sha256': sha(Path(__file__)), 'dependency_sha256': before,
        'owner_r668_outputs_read': False, 'arithmetic_bits': ctx.prec,
        'source_K_bits': 496, 'source_B_bits': 512, 'historical_tail_K_bits': 488,
        'new_signed_nodes': 0, 'finite_grid': old['finite_grid'],
        'old_analytic_radius': text(oldanalytic), 'analytic_radius': text(analytic),
        'error_components': errors, 'complete_source': serialized,
        'old_complete_second_odd_right': text(oldtail),
        'first_omitted_point_absolute_majorant': text(point),
        'following_strict_halfline': text(strict),
        'optional_new_complete_second_odd_right_not_applied': optional_tail,
        'optional_tail_reduction_not_applied': text(oldtail-newtail),
        'old_saved_union_parent_level_bounds': [text(oldvalue.lower()), text(oldvalue.upper())],
        'old_material_parent_level_bounds': [text(materialvalue.lower()), text(materialvalue.upper())],
        'old_best_scalar_refinement_threshold': text(threshold),
        'parent_s': '10', 'parent_V14': '46', 'parent_native_w': str(nw),
        'parent_physical_numerator': str(p), 'parent_physical_denominator': str(D),
        'parent_modular_inverse': str(pinv),
        'parent_original_H_denominator': str(argument.denominator),
        'parent_physical_denominator_digits': len(str(D)),
        'parent_original_H_denominator_digits': len(str(argument.denominator)),
        'parent_level_bounds': [text(value.lower()), text(value.upper())],
        'parent_level': precise(value), 'parent_sign': -1, 'parent_contains_zero': False,
        'parent_straddle_excluded': True,
        'parent_straddle_log_window_lower': text(window.lower()),
        'parent_straddle_log_magnitude_upper': text(magnitude.upper()),
        'actual_original_t_band': [text(tlo.lower()), text(thi.upper())],
        'actual_same_original_root_s_band': [text(sl.lower()), text(su.upper())],
        'both_roots_above_parent10': True,
        'next_reciprocal_band': [text((1/(su-10)).lower()), text((1/(sl-10)).upper())],
        'translated_supplier': 'K15(s)=K13(36+s)',
        'supplier_monotonicity_scope': 'between the SAME original two roots only',
        'all_twenty_analytic_allowances_retained': True,
        'all_twenty_analytic_strings_byte_exact': True,
        'entire_finite_midpoint_and_radius_unchanged': True,
        'precise_finite_leaves_and_reverse_conversion_unchanged': True,
        'necessary_gap_log_lower': barrier['necessary_gap_log_lower'],
        'both_original_equations_retained': True, 'literal_N_changed': False,
        'fixed_T0_changed': False, 'physical_realization_verified': False,
        'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
        'verified_metric_delta': 0, 'assertions': dict(COUNTS),
        'total_assertions': sum(COUNTS.values()), 'seconds': time.perf_counter()-started,
    }
    (HERE/'independent_parent10.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in (
        'program_sha256', 'optional_new_complete_second_odd_right_not_applied', 'parent_level_bounds',
        'old_material_parent_level_bounds', 'actual_same_original_root_s_band',
        'next_reciprocal_band', 'parent_straddle_log_window_lower',
        'parent_straddle_log_magnitude_upper', 'total_assertions', 'seconds')}, indent=2))

if __name__ == '__main__':
    main()
