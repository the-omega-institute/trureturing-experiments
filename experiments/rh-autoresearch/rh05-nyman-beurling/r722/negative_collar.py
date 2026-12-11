"""Complete conditional shift60 collar, retaining the original physical source.

The universal argument uses the full Bernoulli series and the mean value
theorem. Directed finite calculations certify its input inequalities; no
Lean acceptance or original physical-source realization is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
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


def ck(value, name):
    assert value, name
    C[name] += 1


def rd(path):
    return json.loads((ROOT / path).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ab(value):
    value = Q(value)
    return arb(value.numerator) / value.denominator


def st(value):
    return value.str(180, more=True)


def b2(value):
    value %= 1
    return value**2 - value + Q(1, 6)


def main():
    ctx.prec = 60000
    point = rd('r721/signed_cutoff_tail.json')
    src = rd('r696/refined_source.json')
    inp, smooth, phy = rd('r519/input.json'), rd('r519/smooth.json'), rd('r558/joint_supplier.json')
    for path, digest in point['dependency_sha256'].items():
        ck(sha(ROOT / path) == digest, 'fixed_complete_point_dependencies')
    errors = src['error_components']
    ck(len(errors) == 20 and point['all_twenty_original_components'] == errors,
       'all_twenty_original_occurrences_retained')
    signed_keys = ['left', 'omitted_r632_cutoff_increment',
                   'omitted_r608_cutoff_increment', 'omitted_r602_cutoff_increment']
    remaining = {k: v for k, v in errors.items() if k not in signed_keys}
    ck(remaining == point['sixteen_untargeted_components'] and len(remaining) == 16,
       'all_sixteen_unsigned_allowances_byte_exact')
    ck(point['literal_N'] == 'ceil(1/(2Delta))' and point['both_original_equations_retained']
       and point['both_anchored_errors_retained'] and not point['shift61_used'],
       'original_equations_literal_N_anchors_and_chart_retained')
    ck(point['finite_radius_retained'] == src['serialized_finite_radius'] and
       point['reverse_conversion_explicit_radius_retained'] == src['reverse_conversion_explicit_radius'],
       'full_finite_and_reverse_conversion_radii_retained')
    cc = rd('r611/native_child.json')['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = Q(*map(int, cc['r'])) * q
    ck(U0.denominator == 1, 'native_numerator_integral')
    U0 = int(U0)
    U1, rem = divmod(U0*q0+1, q)
    ck(rem == 0 and U1*q-U0*q0 == 1, 'original_unimodular_chart')
    D, E = 166884076*q+34305871*q0, 2768313*q+569074*q0
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    ck(D > 0 and E > 0 and P*E-R*D == -1, 'full_negative_orientation_determinant')
    x = lambda v: (P*v+R)/(D*v+E)
    delta = Q(1, 2**14)
    center = x(Q(1))
    left, right = x(1-delta), x(1+delta)
    H = delta / ((D+E)*(D*(1-delta)+E))
    ck(left-center == H and center-right < H and right < center < left,
       'exact_maximum_displacement_and_orientation')
    ck(center == Q(P+R, D+E), 'same_R721_physical_point')
    wn = Q(34874945, 169652389)
    ck(center == (U0+U1*wn)/(q+q0*wn), 'same_original_native_parameter')
    physical_H = (1000*center+1)/(2001*center+2)
    ck((len(str(center.denominator)), len(str(physical_H.denominator))) == (1464, 4099),
       'full_physical_and_reduced_H_denominators')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y > 1 and Y.rad() < 1, 'absolute_precision_Y_retained')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    normalized = lambda z: arb(smooth['original_window_coordinate']) + Y*ab(z-yc)
    sl, sc, sr = normalized(left), normalized(center), normalized(right)
    ck(-1 < sr and sl < 1, 'entire_convex_physical_window_from_exact_endpoints')
    ck(-arb('0.072') < sr and sl < -arb('0.071'), 'simple_outward_normalized_window')
    # All rational sample checks supplement, and do not replace, the universal
    # determinant proof and the analytic complete-series modulus.
    for j in range(-128, 129):
        v = 1 + delta*Q(j, 128)
        displacement = x(v)-center
        ck(displacement == -(v-1)/((D*v+E)*(D+E)), 'exact_sample_determinant_identity')
        ck(abs(displacement) <= H and right <= x(v) <= left,
           'exact_sample_whole_collar_containment')
    h = ab(H)
    ck(0 < h < arb(1)/2, 'complete_modulus_domain')
    omega = h*(arb(3)/2-h.log())
    slope = Y+1+5/Y
    smooth_budget, total = slope*h, slope*h+omega
    ck(total > 0 and total < arb('1.605e-299'), 'complete_function_transport_budget')
    lower, upper = (arb(s) for s in point['complete_parent_level_bounds'])
    ck(lower > arb('-4.512613144058348e-295') and upper < arb('-4.765391285341663e-296'),
       'R721_outward_point_margins')
    uniform_lower, uniform_upper = lower-total, upper+total
    ck(uniform_upper < 0, 'all_collar_points_strictly_negative_conditionally')
    display = ['-4.512773644058348e-295', '-4.763786285341663e-296']
    ck(arb(display[0]) < uniform_lower and uniform_upper < arb(display[1]),
       'outward_decimal_uniform_negative_enclosure')
    collar_width = 2*delta/((D*(1-delta)+E)*(D*(1+delta)+E))
    ck(left-right == collar_width, 'exact_full_denominator_physical_collar_width')
    width_log = -ab(collar_width).log()
    ck(0 < width_log < 7000 and arb(point['retained_gap_barrier']) > 7000,
       'inherited_gap_barrier_rules_out_straddling_the_collar')
    # Complete-modulus boundary diagnostics: M=floor(1/h), harmonic head,
    # and the entire inverse-square tail. The written proof covers all h.
    for hh in [Q(1, 2), Q(1, 3), Q(1, 7), Q(2, 7), Q(7, 17), Q(1, 1000)]:
        M = (1/hh).__floor__()
        harmonic = sum((Q(1, k) for k in range(1, M+1)), Q(0))
        ck(M <= 1/hh and M >= 1/(2*hh), 'floor_split_boundary_domain')
        bound = ab(hh*harmonic+Q(1, 4*M))
        ck(bound <= ab(hh)*(arb(3)/2-ab(hh).log()), 'harmonic_head_complete_tail_bound')
    for a in [Q(-1, 100), Q(0), Q(1, 100), Q(49, 100), Q(99, 100), Q(1), Q(101, 100)]:
        for b in [Q(-1, 100), Q(0), Q(1, 100), Q(49, 100), Q(99, 100), Q(1), Q(101, 100)]:
            ck(abs(b2(a)-b2(b)) <= min(abs(a-b), Q(1, 4)),
               'periodic_Bernoulli_seam_and_range_diagnostics')
    out = {
        'scope': 'conditional complete-function shift60 root-free closed collar',
        'dependency_sha256': {p: sha(ROOT/p) for p in ['r721/signed_cutoff_tail.json',
            'r696/refined_source.json', 'r611/native_child.json', 'r519/input.json',
            'r519/smooth.json', 'r558/joint_supplier.json']},
        'program_sha256': sha(Path(__file__)), 'delta': str(delta),
        'exact_maximum_displacement': str(H), 'maximum_displacement': st(h),
        'normalized_window_left_center_right': [st(s) for s in [sl, sc, sr]],
        'smooth_slope_cap': st(slope), 'smooth_transport_budget': st(smooth_budget),
        'complete_Phi_modulus': st(omega), 'complete_function_transport_budget': st(total),
        'complete_point_bounds_retained': point['complete_parent_level_bounds'],
        'complete_uniform_bounds': [st(uniform_lower.lower()), st(uniform_upper.upper())],
        'displayed_outward_uniform_bounds': display,
        'negative_upper_margin': st(-uniform_upper),
        'physical_collar_width': st(ab(collar_width)),
        'log_inverse_physical_collar_width': st(width_log),
        'conditional_same_pair_side_alternative': 'h < 1-delta or l > 1+delta',
        'all_twenty_original_components': errors, 'signed_occurrences_retained': signed_keys,
        'sixteen_other_allowances': remaining, 'physical_denominator_digits': [1464, 4099],
        'full_denominators_retained': True, 'both_original_equations_retained': True,
        'literal_N': point['literal_N'], 'both_anchored_errors_retained': True,
        'retained_gap_barrier': point['retained_gap_barrier'], 'shift61_used': False,
        'conditional_collar_root_free': True, 'original_pair_excluded': False,
        'whole_original_region_excluded': False, 'physical_source_realization_verified': False,
        'Lean_acceptance_claimed': False, 'checks': dict(C), 'total_checks': sum(C.values())}
    (HERE/'negative_collar.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ['maximum_displacement', 'complete_Phi_modulus',
        'complete_function_transport_budget', 'complete_uniform_bounds',
        'displayed_outward_uniform_bounds', 'normalized_window_left_center_right', 'total_checks']}, indent=2))


if __name__ == '__main__':
    main()
