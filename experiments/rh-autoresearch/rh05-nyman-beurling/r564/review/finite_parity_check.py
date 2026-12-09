"""Independent finite-parity and actual-physical-band supporting controls.

Requires Python >= 3.12 and python-flint. The source reconstruction and smooth
slope suppliers are inherited conditions; no root uniqueness or Lean acceptance
is asserted. No r564 producer is imported or read.
"""
from collections import Counter
from fractions import Fraction as Q
from math import floor, gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
ALPHA = (arb(5).sqrt() - 1) / 2
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()


def ck(value, name):
    assert value, name
    COUNTS[name] += 1


def ball(value):
    value = Q(value)
    return arb(value.numerator) / value.denominator


def rational(value):
    return Q(str(value.fmpq()))


def outer(value):
    return [value.lower().str(65), value.upper().str(65)]


def hull(lo, hi):
    return arb((lo + hi) / 2, ((hi - lo) / 2).upper())


def read(name):
    return json.loads((ROOT / name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fraction(value):
    return value - floor(value)


def harmonic(n):
    return sum((Q(1, k) for k in range(1, n + 1)), Q(0))


def raw_statistic(x, n):
    return sum(((2 * fraction(k * x) - 1) / k
                for k in range(1, n + 1)), Q(0))


def symmetric_statistic(x, n):
    return raw_statistic(x, n) + harmonic(n // x.denominator) / x.denominator


def finite_controls():
    """Exercise finite rational endings and floor cutoffs with exact arithmetic."""
    cases = Counter()
    for q in range(2, 36):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            original = Q(p, q)
            for N in (1, 2, 7, 19, 53):
                x, n, w = original, N, Q(1)
                states, sizes, weights = [], [], []
                while x and n:
                    j = len(states)
                    states.append(x)
                    sizes.append(n)
                    weights.append(w)
                    m = floor(n * x)
                    ell_argument = 1 / x if m else Q(n)
                    ck(1 <= ell_argument <= n <= N,
                       'every_charged_log_bounded_by_log_original_cutoff')
                    ck(ell_argument <= 1 / x,
                       'saturated_log_does_not_exceed_geometric_log')
                    ck(n >= N * w - j, 'exact_floor_cutoff_loss')
                    next_w = w * x
                    next_x = fraction(1 / x)
                    if not m:
                        cases['saturation'] += 1
                        break
                    if not next_x:
                        cases['rational_termination'] += 1
                        break
                    x, n, w = next_x, m, next_w
                weights.append(next_w)
                for j in range(1, len(states)):
                    a_j = floor(1 / states[j - 1])
                    ck(weights[j - 1] == a_j * weights[j] + weights[j + 1],
                       'exact_three_weight_recurrence')
                for L in range(1, len(states)):
                    js = list(range(L, len(states), 2))
                    last = js[-1]
                    actual = sum((weights[j] for j in js), Q(0))
                    deficit = sum(((floor(1 / states[j - 1]) - 1) * weights[j]
                                   for j in js), Q(0))
                    ck(actual == weights[L - 1] - weights[last + 1] - deficit,
                       'exact_parity_telescope_with_terminal_deficit')
                    ck(actual < weights[L - 1], 'strict_finite_parity_bound')
                ck(sum(weights[:-1], Q(0)) < 4,
                   'finite_total_weight_correction_bound')
                even_descendants = sum(weights[2:-1:2], Q(0))
                ck(even_descendants < original and ball(even_descendants) < ALPHA,
                   'finite_golden_even_descendant_envelope')
                if len(states) >= 3:
                    u = states[2]
                    descendant_remainder = sum(weights[4:-1:2], Q(0)) / weights[2]
                    a, b = floor(1 / states[0]), floor(1 / states[1])
                    ck(even_descendants == weights[2] * (1 + descendant_remainder),
                       'exact_two_stage_parity_recursion')
                    ck(weights[2] == 1 / (a * (b + u) + 1),
                       'exact_two_stage_reciprocal_denominator')
                ck(sum(weights[1:-1:2], Q(0)) < 2 * original,
                   'coarse_odd_mass_for_prefix_cutoff_acquisition')
                ck(symmetric_statistic(original, N) - raw_statistic(original, N)
                   == harmonic(N // q) / q, 'exact_right_to_symmetric_seam')
    for n in (1, 2, 7, 19):
        ck(symmetric_statistic(Q(0), n) == 0,
           'rational_zero_state_has_zero_symmetric_statistic')
        ck(raw_statistic(Q(0), n) == -harmonic(n),
           'right_convention_at_zero_is_not_zero')
    ck(all(cases.values()), 'both_finite_terminal_modes_exercised')

    # A discarded full geometric log at an already saturated first stage
    # would incorrectly charge log(10000) instead of the true log(3).
    ck(floor(3 * Q(1, 10000)) == 0 and Q(3) < 10000,
       'counterexample_to_unsaturated_log_at_cutoff')
    f0, f1 = 1, 1
    for _ in range(100):
        f0, f1 = f1, f0 + f1
    x, w, ws = Q(f0, f1), Q(1), []
    while x:
        ws.append(w)
        w, x = w * x, fraction(1 / x)
    odd_mass = sum(ws[1::2], Q(0))
    ck(Q('0.999999999999999999') < odd_mass < 1,
       'rational_family_approaches_sharp_universal_parity_constant')
    even_mass = sum(ws[2::2], Q(0))
    ck(ball(even_mass) < ALPHA and abs(ball(even_mass) - ALPHA) < arb('1e-18'),
       'rational_family_approaches_sharp_golden_even_mass')
    return dict(cases)


def physical_controls():
    inp, geo = read('r519/input.json'), read('r519/anchor_exclusion.json')
    saved = read('r563/denominator_discrepancy.json')['physical']
    for name, fingerprint in saved['inputs_sha256'].items():
        ck(sha(ROOT / name) == fingerprint, 'inherited_physical_input_fingerprint')
    inherited = read('r558/joint_supplier.json')['physical']
    q0, r0, p0, v0, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, r = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])
    ck(v0 * q0 - p0 * r0 == 1 and pp * q - p * r == -1,
       'unchanged_original_physical_chart_determinants')
    s = Q(253213163, 1337468359)
    z = (1 + s) / (2 + s)
    t = (p + pp * z) / (q + r * z)
    star = integer + (p0 + v0 * t) / (q0 + r0 * t)
    radius = Q(1, 2 * star.denominator**2)
    ck(star.denominator != s.denominator,
       'terminal_cusp_denominator_not_substituted_for_physical_denominator')
    stored = saved['conditional_all_original_root_offsets_R']
    offsets = [rational(arb(stored[0]).lower()), rational(arb(stored[1]).upper())]
    endpoints = [star + off * radius for off in offsets]
    ck(all(floor(v) == integer for v in endpoints),
       'unchanged_full_physical_integer_part')
    original = [v - integer for v in endpoints]
    states, weights = original[:], [Q(1), Q(1)]
    P, prefix_weight = arb(0), Q(0)
    digits = []
    cp, cc, qp, qc = 1, 0, 0, 1
    min_weight = Q(1)
    while min(states) > 0:
        aa = [floor(1 / v) for v in states]
        if aa[0] != aa[1]:
            break
        low = (ball(max(weights)) * ball(min(states)).log()).lower()
        high = (ball(min(weights)) * ball(max(states)).log()).upper()
        ck(low <= high, 'outward_signed_prefix_log_term')
        P += (-1)**len(digits) * hull(low, high)
        prefix_weight += max(weights)
        digits.append(aa[0])
        weights = [w * x for w, x in zip(weights, states)]
        for x, w in zip(original, weights):
            ck(w == abs(qc * x - cc), 'exact_correlated_affine_transfer_weight')
        cp, cc, qp, qc = cc, aa[0] * cc + cp, qc, aa[0] * qc + qp
        states = [1 / x - aa[0] for x in states]
        min_weight = min(min_weight, *weights)
    ck(len(digits) == 2767 and digits[-2:] == [34, 17],
       'same_2767_digit_original_physical_cylinder')
    ck(digits[:-2] == read('r560/finite_wilton.json')['original_band']['digits'],
       'unchanged_original_2765_digit_prefix')
    ck(0 < min(states) < max(states) < 1, 'rational_band_inside_common_cf_cylinder')
    geometric_log_upper = (-ball(min(states)).log()).upper()
    ck(geometric_log_upper < 5, 'stage2767_excluded_with_saturation_retained')

    # Incorporate stage 2767 as a signed term, then start the finite remainder
    # at the even stage 2768. Only its odd descendants can increase D*.
    low = (ball(max(weights)) * ball(min(states)).log()).lower()
    high = (ball(min(weights)) * ball(max(states)).log()).upper()
    P2768 = P - hull(low, high)
    prefix_weight += max(weights)
    next_weights = [w * x for w, x in zip(weights, states)]
    signed_errors = [qc * x - cc for x in original]
    ck(signed_errors[0] * signed_errors[1] > 0,
       'single_affine_weight_sign_on_entire_physical_band')
    for x, w in zip(original, next_weights):
        ck(w == abs(qc * x - cc), 'stage2768_exact_affine_endpoint_weight')
    next_weight_upper = max(next_weights)
    ck(ball(min(states)) < ALPHA < ball(max(states)),
       'sharp_golden_tail_lies_inside_same_physical_band')
    golden_mass = ALPHA / (arb(qc) + arb(qp) * ALPHA)
    ck(golden_mass < ball(next_weight_upper),
       'golden_mass_stronger_than_correlated_affine_endpoint_bound')
    for x, w in zip(states, weights):
        ck(w == 1 / (qc + qp * x), 'exact_physical_transfer_in_tail_coordinate')
    min_weight = min(min_weight, *next_weights)
    Y = arb(inherited['fresh_Y_ball_absolute_precision_retained'])

    # The initial necessary finite-root secant also guarantees that no floor
    # cutoff can terminate before this fixed prefix is processed. No exact root
    # or replacement rational-center pair is introduced in this acquisition.
    coarse_log_N = (Y.lower() - arb(93) / 4) / (2 * ball(max(original)))
    ck(coarse_log_N.lower() + ball(min_weight).log().lower()
       > arb(len(digits) + 3).log().upper(),
       'both_root_equations_force_cutoff_survival_through_stage2768')
    prefix_error = 2 * ball(prefix_weight)
    tail_error = 8 * ball(next_weight_upper)
    numerator = Y.lower() - arb(61) / 4 - P2768.upper() - prefix_error.upper() - tail_error.upper()
    affine_threshold = numerator / ball(next_weight_upper)
    threshold = numerator / golden_mass.upper()
    certified = Q('8.7389855626e4056')
    ck(numerator > 0 and threshold.lower() > ball(certified),
       'directed_later_odd_stage_log_threshold')
    ck(affine_threshold.lower() > arb('40.45') * arb('1.43e4055'),
       'stronger_than_retained_r560_threshold')
    ck(threshold.lower() > arb('1.5106') * affine_threshold.upper(),
       'golden_bound_improves_affine_threshold')
    cutoff_extra = -golden_mass.log()
    ck(cutoff_extra.lower() > arb(3281),
       'later_charged_weight_adds_to_actual_log_gap_bound')
    for delta in (Q(1, 2), Q(1, 3), Q(2, 7), Q(1, 100000)):
        a = 1 / (2 * delta)
        N = -((-a.numerator) // a.denominator)
        ck(N <= 1 / delta, 'actual_gap_ceiling_bound_for_log_conversion')

    return {
        'input_sha256': {name: sha(ROOT / name) for name in
            ('r519/input.json', 'r519/anchor_exclusion.json',
             'r558/joint_supplier.json', 'r560/finite_wilton.json',
             'r563/denominator_discrepancy.json')},
        'full_physical_star': str(star),
        'full_physical_radius': str(radius),
        'outward_root_offsets_R_exact': [str(v) for v in offsets],
        'common_cf_digits': len(digits),
        'next_digits': digits[-2:],
        'stage2767_geometric_phase_range': [outer(ball(v)) for v in states],
        'stage2767_weight_endpoints': [outer(ball(v)) for v in weights],
        'stage2768_weight_endpoints': [outer(ball(v)) for v in next_weights],
        'stage2768_affine_uniform_upper': outer(ball(next_weight_upper)),
        'sharp_later_odd_mass_upper': outer(golden_mass),
        'sharp_bound_alpha': outer(ALPHA),
        'q2767': str(qc), 'q2766': str(qp),
        'prefix_P2768_enclosure': outer(P2768),
        'prefix_correction_radius_upper': outer(prefix_error),
        'tail_correction_radius_upper': outer(tail_error),
        'actual_Y': outer(Y),
        'necessary_later_odd_log_lower': outer(threshold.lower()),
        'coarser_affine_log_lower': outer(affine_threshold.lower()),
        'certified_later_odd_log_threshold': str(certified),
        'actual_gap_necessary_condition': 'Delta < exp(-8.7389855626e4056)',
        'extra_actual_log_gap_debit_from_Nj_le_Nwj': outer(cutoff_extra),
        'refined_actual_gap_condition': 'log(1/Delta) > Tsharp + log(1/Bsharp)',
        'stage_at_least': 2769,
        'parity_identity': 'sum_{j=L,L+2,...,T} w_j = w_(L-1)-w_(T+1)-sum (a_j-1)*w_j',
        'rational_termination_and_saturation_retained': True,
        'symmetric_seam_and_nonnegative_right_seam_debit_retained': True,
        'both_original_root_equations_and_actual_gap_cutoff_retained': True,
        'conditional_on_inherited_physical_reconstruction_and_smooth_suppliers': True,
        'root_uniqueness': False,
        'later_stage_compatibility_excluded': False,
        'new_Lean_acceptance': False,
        'RH_invoked': False,
    }


def main():
    modes = finite_controls()
    physical = physical_controls()
    result = {'scope': 'Independent written-math supporting controls, no Lean acceptance',
              'program_sha256': sha(Path(__file__)), 'finite_terminal_cases': modes,
              'physical': physical, 'assertions': dict(COUNTS),
              'total_assertions': sum(COUNTS.values()), 'native_exit': 0}
    (HERE / 'finite_parity_check.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'finite_terminal_cases': modes,
                      'sharp_later_odd_mass_upper': physical['sharp_later_odd_mass_upper'],
                      'necessary_later_odd_log_lower': physical['necessary_later_odd_log_lower'],
                      'native_exit': 0}, indent=2))


if __name__ == '__main__':
    main()
