"""Independent exact controls for finite CF stopping and its three parent branches.

These finite controls do not acquire roots, verify analytic suppliers, or establish
Lean acceptance. The quadratic arithmetic class is reused from the prior round's
parent-selection controls; no same-round producer source is imported.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / 'r620' / 'parent_selection.py'
spec = spec_from_file_location('independent_prior_quad', PRIOR)
prior = module_from_spec(spec)
sys.modules[spec.name] = prior
spec.loader.exec_module(prior)
Q = prior.Quad
g = Q(F(-1, 2), F(1, 2))
C = F(5, 17)
counts = Counter()


def ck(condition, label):
    assert condition, label
    counts[label] += 1


def ceil_f(value):
    return -((-value.numerator) // value.denominator)


def prefix_matrix(digits):
    pm2, pm1, qm2, qm1 = 0, 1, 1, 0
    for digit in digits:
        pm2, pm1 = pm1, digit * pm1 + pm2
        qm2, qm1 = qm1, digit * qm1 + qm2
    return pm1, pm2, qm1, qm2


def realize(digits, tail):
    p, pp, q, qp = prefix_matrix(digits)
    return (p + pp * tail) / (q + qp * tail)


def stopping(x, gap, cap):
    a0 = x.floor()
    digits, tails, matrices = [a0], [x - a0], [prefix_matrix([a0])]
    p, pp, q, qp = matrices[-1]
    ell = F(1, q * (q + qp))
    previous_ell = None
    while ell > gap:
        inverse = tails[-1].inv()
        digit = inverse.floor()
        ck(digit >= 1, 'positive_complete_quotient_digit')
        digits.append(digit)
        tails.append(inverse - digit)
        matrices.append(prefix_matrix(digits))
        p, pp, q, qp = matrices[-1]
        previous_ell, ell = ell, F(1, q * (q + qp))
    n = len(digits) - 1
    ck(n >= 1 and ell <= gap < previous_ell, 'first_small_cylinder_stop')
    left, right = sorted([F(p, q), F(p + pp, q + qp)])
    ck(right - left == ell, 'exact_cylinder_length')
    ck(left < x < right, 'midpoint_inside_stopping_cylinder')
    ck(realize(digits, tails[-1]) == x, 'exact_complete_quotient_reconstruction')
    ck(pp * q - p * qp == (-1) ** n, 'convergent_orientation_parity')
    alpha = realize(digits, g)
    ck(left < alpha < right, 'all_one_center_same_cylinder')
    ck(abs(alpha - x) < ell <= gap, 'all_one_center_midpoint_distance')
    radius = F(3, 2) * gap
    ck(abs(x - gap / 2 - alpha) < radius and
       abs(x + gap / 2 - alpha) < radius, 'pair_covered_at_three_halves_radius')
    offenders = [i for i in range(1, len(digits)) if digits[i] > cap]
    if not offenders:
        ck(all(d <= cap for d in digits[1:]), 'controlled_prefix_digit_cap')
        return 'controlled'
    i = offenders[0]
    ck(all(d <= cap for d in digits[1:i]), 'first_offending_digit_only')
    p, pp, q, qp = matrices[i - 1]
    B, u = digits[i], tails[i]
    rho = F(p, q)
    signed = Q((-1) ** (i - 1)) / (q * q * (B + u + F(qp, q)))
    ck(x - rho == signed, 'exact_signed_parent_distance')
    distance = abs(x - rho)
    ck(F(1, (B + 2) * q * q) < distance < F(1, B * q * q),
       'physical_parent_height_bounds')
    return check_branch(x, gap, rho, B)


def check_branch(x, gap, rho, B):
    distance, half = abs(x - rho), gap / 2
    y, z, q = x - half, x + half, rho.denominator
    if distance <= half:
        ck(y <= rho <= z, 'internal_parent_membership')
        return 'internal'
    ck(rho < y or rho > z, 'external_parent_membership')
    ratio = (distance + half) / (distance - half)
    if distance <= 3 * half:
        ck(ratio >= 2, 'comparable_parent_ratio')
        if B >= 7:
            ck(q * q * (distance + half) < F(2, B) <= F(2, 7) < C,
               'comparable_parent_full_height_budget')
        return 'comparable'
    ck(ratio < 2, 'remote_parent_ratio_below_two')
    return 'remote'


def stopping_controls():
    branches = Counter()
    seeds = [[0], [0, 1], [0, 2, 3], [1, 4, 1, 7],
             [-2, 3, 2, 8], [0, 4, 32012]]
    for seed in seeds:
        x = realize(seed, g)
        for bits in [4, 8, 16, 32, 64, 128]:
            for cap in [3, 7, 32011]:
                branch = stopping(x, F(1, 2 ** bits), cap)
                branches[branch] += 1
    return branches


def forced_branch_controls():
    branches = Counter()
    for prefix in [[0], [0, 2], [1, 3, 2], [-1, 1, 4, 2]]:
        p, pp, q, qp = prefix_matrix(prefix)
        for B in [7, 8, 20, 32012]:
            x = realize(prefix, Q(1) / (B + g))
            rho = F(p, q)
            distance = abs(x - rho)
            ck(x - rho == Q((-1) ** (len(prefix) - 1)) /
               (q * q * (B + g + F(qp, q))), 'forced_parent_parity')
            for multiplier, expected in [(F(2), 'internal'), (F(1), 'comparable'),
                                         (F(1, 10), 'remote')]:
                gap = multiplier / (B * q * q)
                branch = check_branch(x, gap, rho, B)
                ck(branch == expected, 'each_parent_branch_nonempty')
                branches[branch] += 1
                native = ceil_f(F(1, 2) / gap)
                ck(F(1, 2) <= native * gap < 1,
                   'forced_case_literal_pair_cutoff')
    ck(all(branches[k] > 0 for k in ['internal', 'comparable', 'remote']),
       'all_three_branches_realized')
    return branches


def physical_denominator_controls():
    cases = 0
    for q in range(2, 13):
        for qp in range(1, q):
            if gcd(q, qp) != 1:
                continue
            for sign in [-1, 1]:
                P0 = (-sign * pow(qp, -1, q)) % q
                P1 = (sign + P0 * qp) // q
                ck(P1 * q - P0 * qp == sign, 'physical_chart_determinant')
                for denominator in range(2, 8):
                    for numerator in range(1, denominator):
                        w = F(numerator, denominator)
                        h, s = w.numerator, w.denominator
                        num, den = P0 * s + P1 * h, q * s + qp * h
                        ck(gcd(num, den) == 1 and F(num, den).denominator == den,
                           'literal_physical_denominator_not_terminal_height')
                        ck(F(num, den) == (P0 + P1 * w) / (q + qp * w),
                           'physical_rational_transport')
                        v = w + F(1, 100)
                        diff = ((P0 + P1 * v) / (q + qp * v) - F(num, den))
                        ck(diff == sign * (v - w) / ((q + qp * v) * (q + qp * w)),
                           'physical_chart_both_orientations')
                        cases += 1
    return cases


def quadratic_remote_controls():
    records = []
    for P0, P1, q, qp in [(0, 1, 1, 1), (1, 1, 2, 1), (2, 1, 5, 2)]:
        ck(P1 * q - P0 * qp == 1, 'quadratic_base_chart_unimodular')
        chart = lambda w: (P0 + P1 * w) / (q + qp * w)
        for B in [8, 20, 32012]:
            q1 = 4 * q + qp
            a, b = B * (4 * P0 + P1) + P0, 4 * P0 + P1
            c, d = B * q1 + q, q1
            ck(b * c - a * d == 1, 'embedded_counterfamily_chart_determinant')
            alpha = (a + b * g) / (c + d * g)
            w = Q(1) / (4 + Q(1) / (B + g))
            ck(alpha == chart(w) and F(1, 5) < w < F(1, 4),
               'large_digit_counterfamily_in_retained_tail_band')
            J = c * c - c * d - d * d
            K = -2 * a * c + b * c + a * d + 2 * b * d
            H = a * a - a * b - b * b
            ck(J > 0 and K * K - 4 * J * H == 5, 'embedded_discriminant_five')
            ck(J * alpha * alpha + K * alpha + H == Q(0),
               'embedded_exact_quadratic_root')
            ck(2 * J * alpha + K == Q(0, 1), 'embedded_signed_root_derivative')
            lower, upper = F(a, c), F(a + b, c + d)
            ck(alpha - lower > F(1, 12 * c * c) and
               upper - alpha > F(1, 12 * c * c), 'forbidden_cylinder_positive_margin')
            ck(C * (Q(0, 1) + F(1, 5)) < 1,
               'all_denominator_parent_norm_contradiction_constant')
            for denom in range(1, 18):
                center = (denom * alpha).floor()
                for num in range(center - 2, center + 3):
                    rho = F(num, denom)
                    p, physical_q = rho.numerator, rho.denominator
                    norm = J * p * p + K * p * physical_q + H * physical_q * physical_q
                    diff = Q(rho) - alpha
                    ck(norm != 0, 'finite_norm_nonzero')
                    ck(physical_q * physical_q * diff * (Q(0, 1) + J * diff) == Q(norm),
                       'finite_norm_exact_identity')
                    ck(physical_q * physical_q * abs(diff) *
                       (Q(0, 1) + J * abs(diff)) >= 1, 'finite_norm_lower_bound')
            for j in [0, 8, 32]:
                gap = F(1, 10 * J * 2 ** j)
                native = 5 * J * 2 ** j
                ck(native == ceil_f(F(1, 2) / gap) and native * gap == F(1, 2),
                   'counterfamily_literal_native_cutoff')
                ck(F(3, 2) * J * gap <= F(1, 5),
                   'counterfamily_uniform_parent_norm_radius')
                parent = chart(F(1, 4))
                ck(check_branch(alpha, gap, parent, B) == 'remote',
                   'counterfamily_first_large_digit_parent_remote')
            records.append({'B': B, 'q': q, 'q_previous': qp,
                            'J': J, 'native_cutoff_j0': 5 * J})
    return records


def finite_cutoff_controls():
    records = []
    for bits in [10, 100, 9602, 10000]:
        gap = F(1, 2 ** bits)
        radius = F(3, 2) * gap
        native = ceil_f(F(1, 2) / gap)
        auxiliary = ceil_f(F(1) / (radius * radius))
        ck(F(1, 3) / radius <= native <= F(2) / (radius * radius),
           'BA_branch_literal_N_finite_recursion_range')
        ck(F(1, 3) / radius <= auxiliary <= F(2) / (radius * radius),
           'BA_branch_auxiliary_cutoff_range')
        ck(F(1, 4) / (auxiliary * gap) <= F(3, 8) * radius,
           'BA_branch_complete_tail_three_eighths_radius')
        if radius <= F(1, 2 ** 9600):
            ck(F(1, 2 ** 2350) + F(3, 8) * radius < F(1, 2 ** 2300),
               'BA_branch_tail_binary_slack_given_prior_E_bound')
        records.append({'gap_bits': bits, 'native_bits': native.bit_length(),
                        'auxiliary_bits': auxiliary.bit_length()})
    return records


def main():
    stopped = stopping_controls()
    forced = forced_branch_controls()
    physical = physical_denominator_controls()
    quadratic = quadratic_remote_controls()
    cutoff = finite_cutoff_controls()
    output = {
        'scope': 'independent finite exact controls; no roots, analytic acceptance or Lean verification',
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'prior_quadratic_arithmetic_sha256': hashlib.sha256(PRIOR.read_bytes()).hexdigest(),
        'stopping_branches': dict(stopped), 'forced_branches': dict(forced),
        'physical_rational_cases': physical, 'quadratic_remote_cases': quadratic,
        'cutoff_cases': cutoff, 'assertions': dict(counts),
        'total_assertions': sum(counts.values()), 'verified_metric_delta': 0,
        'limits': ['the analytic finite-reciprocity identity and prior E bound are not proved here',
                   'finite controls support the written all-denominator norm argument',
                   'neither counterfamily endpoint is asserted to satisfy the original equations']}
    HERE.joinpath('independent_stopping.json').write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps({'assertions': output['total_assertions'],
                      'stopping_cases': sum(stopped.values()),
                      'forced_cases': sum(forced.values()),
                      'physical_rational_cases': physical,
                      'quadratic_remote_cases': len(quadratic),
                      'verified_metric_delta': 0}))


if __name__ == '__main__':
    main()
