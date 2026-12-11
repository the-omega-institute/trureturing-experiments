"""Independent arithmetic audit of a complete rational-anchor left screen.

The infinite Bernoulli-series deduction remains written mathematics; this
program tests its finite identities and certifies actual inherited inputs.
"""
from collections import Counter
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
COUNTS = Counter()


def check(value, label):
    assert value, label
    COUNTS[label] += 1


def load(name):
    return json.loads((BASE / name).read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def out(value):
    return value.str(150, more=True)


def fractional(value):
    return value - value.numerator // value.denominator


def B2(value):
    value = fractional(value)
    return value * (value - 1) + F(1, 6)


def finite_review():
    ctx.prec = 768
    examples = 0
    for den in range(1, 17):
        for num in range(-2 * den, 2 * den + 1):
            if gcd(num, den) != 1:
                continue
            r = F(num, den)
            for j, k in [(2, 1), (5, 2), (11, 3), (19, 5)]:
                t = F(k, den * j)
                cutoff = (1 / (den * t)).numerator // (1 / (den * t)).denominator
                check(0 < t <= F(1, 2 * den), 'rational_cusp_domain')
                check(cutoff >= 2 and F(1, 2 * den) <= cutoff * t <= F(1, den),
                      'complete_tail_cutoff_bounds')
                hs = F(0)
                period = []
                for n in range(1, den + 1):
                    sn = F(1) if n % den == 0 else 2 * fractional(n * r) - 1
                    period.append(sn)
                check(sum(period) == 1, 'exact_period_average')
                centered = F(0)
                for sn in period:
                    centered += sn - F(1, den)
                    check(abs(centered) <= den, 'exact_centered_partial_sum')
                direct, centered_weight, harmonic = F(0), F(0), F(0)
                for n in range(1, cutoff + 1):
                    sn = F(1) if n % den == 0 else 2 * fractional(n * r) - 1
                    term = (B2(n * r) - B2(n * (r - t))) / (n * n * t)
                    check(term == sn / n - t, 'left_cusp_sign_and_seam_identity')
                    direct += term
                    centered_weight += (sn - F(1, den)) / n
                    harmonic += F(1, n)
                check(direct == harmonic / den + centered_weight - cutoff * t,
                      'quadratic_head_term_retained')
                check(abs(centered_weight) <= den, 'finite_Abel_bound')
                tailcap = F(1, 4) / (cutoff * t)
                direct_tail = F(0)
                for n in range(cutoff + 1, cutoff + 25):
                    z = (B2(n * r) - B2(n * (r - t))) / (n * n * t)
                    check(abs(z) <= F(1, 4 * n * n) / t, 'complete_range_tail_summand')
                    direct_tail += z
                check(abs(direct_tail) <= tailcap, 'finite_tail_inside_complete_cap')
                cb = arb(3) * den / 2 + ((2 * arb(den)).log() + 1) / den
                check(abs(ball(direct) + ball(t).log() / den) + ball(tailcap) < cb,
                      'full_rational_cusp_constant')
                examples += 1
    for den in range(1, 9):
        for constant in [-4, -1, 0, 2]:
            ts = (arb(den * constant) - 1).exp()
            for ratio in [F(1, 100), F(1, 2), F(9, 10), F(11, 10), F(2), F(50)]:
                t = ts * ball(ratio)
                value = t * (-t.log() / den + constant)
                check(value < ts / den, 'unrestricted_scalar_maximum')
            check((arb(den * constant) - 1 - ts.log()).contains(0),
                  'critical_point_log_identity')
    return {'rational_examples': examples}


def physical_review():
    ctx.prec = 60000
    previous = load('r721/signed_cutoff_tail.json')
    source = load('r696/refined_source.json')
    native = load('r611/native_child.json')['centers'][-1]
    smooth = load('r519/smooth.json')
    initial = load('r519/input.json')
    oldside = load('r723/left_window.json')
    check(previous['all_twenty_original_components'] == source['error_components'],
          'all_twenty_components_byte_exact')
    check(len(source['error_components']) == 20, 'twenty_original_occurrences')
    signed_names = {'left', 'omitted_r632_cutoff_increment',
                    'omitted_r608_cutoff_increment', 'omitted_r602_cutoff_increment'}
    check(set(previous['sixteen_untargeted_components']) == set(source['error_components']) - signed_names,
          'sixteen_other_allowances_preserved')
    check(previous['finite_radius_retained'] == source['serialized_finite_radius']
          and previous['reverse_conversion_explicit_radius_retained'] == source['reverse_conversion_explicit_radius'],
          'both_finite_and_reverse_radii_retained')
    check(previous['both_original_equations_retained']
          and previous['both_anchored_errors_retained']
          and previous['literal_N'] == 'ceil(1/(2Delta))'
          and not previous['shift61_used'], 'unchanged_original_contract')
    q, qp = int(native['q']), int(native['qprev'])
    u0q = F(*map(int, native['r'])) * q
    check(u0q.denominator == 1, 'native_exact_numerator')
    u0 = int(u0q)
    u1, residue = divmod(u0 * qp + 1, q)
    check(residue == 0 and q * u1 - qp * u0 == 1, 'native_unimodularity')
    p = 166884076 * u0 + 34305871 * u1
    r0 = 2768313 * u0 + 569074 * u1
    d = 166884076 * q + 34305871 * qp
    e = 2768313 * q + 569074 * qp
    check(p * e - r0 * d == -1 and d > 0 and e > 0, 'full_physical_chart_orientation')
    chart = lambda v: (p * v + r0) / (d * v + e)
    center = chart(F(1))
    Y = arb(load('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    check(Y.rad() < 1 and Y > arb('4e2631'), 'absolute_precision_Y')
    m, M = Y - 1 - 5 / Y, Y + 1 + 5 / Y
    check(m > 0 and m < M, 'oriented_smooth_slopes')
    origin = F(int(initial['y_num']), int(initial['y_den']))
    sigma_origin = arb(smooth['original_window_coordinate'])
    lo, hi = map(arb, previous['complete_parent_level_bounds'])
    diameter = 2 / Y
    rows = {}
    for v in [F(7, 8), F(6, 7), F(17, 20), F(4, 5)]:
        anchor = chart(v)
        distance = anchor - center
        check(distance == (1 - v) / ((d * v + e) * (d + e)) > 0,
              'exact_full_denominator_anchor_displacement')
        h = ball(distance)
        omega = h * (arb(3) / 2 - h.log())
        upper = hi + M * h + omega
        lower = lo + m * h - omega
        window_coordinate = sigma_origin + Y * ball(anchor - origin)
        check(-1 < window_coordinate < 1, 'actual_anchor_in_original_W')
        b = anchor.denominator
        check(diameter < arb(1) / (2 * b), 'entire_left_window_inside_rational_screen_domain')
        cb = arb(3) * b / 2 + ((2 * arb(b)).log() + 1) / b
        logcap = arb(b) * (cb - m) - 1 - arb(b).log()
        check(logcap < arb('-1e4094'), 'complete_cusp_allowance_log_bound')
        check(v < 1 - F(1, 2**14), 'anchor_strictly_beyond_old_edge')
        negative = upper < 0
        row = {'chart_coordinate': str(v),
               'physical_rational_numerator_sha256': hashlib.sha256(str(anchor.numerator).encode()).hexdigest(),
               'physical_rational_denominator': str(b),
               'physical_denominator_digits': [len(str(b)), len(str(((1000 * anchor + 1) / (2001 * anchor + 2)).denominator))],
               'exact_displacement_sha256': hashlib.sha256(str(distance).encode()).hexdigest(),
               'physical_displacement': out(h), 'F_anchor_lower_bound': out(lower.lower()),
               'F_anchor_upper_bound': out(upper.upper()), 'negative_level_certified': bool(negative),
               'log_cusp_allowance': out(logcap), 'window_coordinate': out(window_coordinate),
               'entire_left_original_window_covered': True}
        if negative:
            logmargin = (-upper).log()
            check(logcap < logmargin, 'strict_complete_cusp_allowance_smaller_than_negative_level')
            check(logcap < arb('1e-300').log(), 'cusp_allowance_smaller_than_explicit_decimal_budget')
            check(upper + arb('1e-300') < 0, 'outward_root_free_uniform_margin')
            row['log_negative_margin'] = out(logmargin)
            row['screen_uniform_upper_bound_using_1e_minus_300_budget'] = out((upper + arb('1e-300')).upper())
        else:
            check(lower < 0 < upper, 'transport_only_does_not_resolve_this_anchor')
        rows[str(v)] = row
    return {'anchors': rows, 'all_twenty_original_components': source['error_components'],
            'sixteen_other_allowances': previous['sixteen_untargeted_components'],
            'four_signed_occurrences': sorted(signed_names),
            'point_bounds_retained': previous['complete_parent_level_bounds'],
            'literal_N': previous['literal_N'],
            'both_original_equations_retained': True, 'both_anchored_errors_retained': True,
            'full_denominators_retained': True, 'retained_gap_barrier': previous['retained_gap_barrier'],
            'shift61_used': False, 'original_pair_excluded': False,
            'physical_realization_verified': False, 'Lean_acceptance_claimed': False}


def main():
    finite = finite_review()
    physical = physical_review()
    dependencies = ['r721/signed_cutoff_tail.json', 'r696/refined_source.json',
                    'r611/native_child.json', 'r519/smooth.json', 'r519/input.json',
                    'r558/joint_supplier.json', 'r723/left_window.json']
    result = {'scope': 'independently implemented finite and directed review of conditional rational-anchor screens',
              'program_sha256': digest(Path(__file__)),
              'dependencies': {p: digest(BASE / p) for p in dependencies},
              'finite_diagnostics': finite, 'physical': physical,
              'checks': dict(COUNTS), 'total_checks': sum(COUNTS.values()),
              'r725_producer_artifacts_read_before_seal': False,
              'formal_acceptance_claimed': False}
    (HERE / 'rational_screen_review.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'total_checks': result['total_checks'], 'anchors':
          {v: {k: row[k] for k in ['F_anchor_upper_bound', 'negative_level_certified', 'log_cusp_allowance']}
           for v, row in physical['anchors'].items()}}, indent=2))


if __name__ == '__main__':
    main()
