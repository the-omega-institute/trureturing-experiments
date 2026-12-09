#!/usr/bin/env python3
"""Finite controls for a cutoff-free Wilton prefix supplier.

Exact rational continued-fraction geometry and directed Arb log integration.
These fixtures do not verify the inherited physical root suppliers or Lean.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import random

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
counts: Counter[str] = Counter()


def check(claim, label):
    if not bool(claim):
        raise AssertionError(label)
    counts[label] += 1


def ball(v):
    v = F(v)
    return arb(v.numerator) / v.denominator


def ceil(v):
    return -(-v.numerator // v.denominator)


def continuants(digits):
    ps, qs = [1, 0], [0, 1]
    for a in digits:
        ps.append(a * ps[-1] + ps[-2])
        qs.append(a * qs[-1] + qs[-2])
    return ps, qs


def weights(digits, t):
    ws, ss = [F(1), F(t)], [0, 1]
    for a in digits:
        ws.append(ws[-2] - a * ws[-1])
        ss.append(ss[-2] - a * ss[-1])
    return ws, ss


def prefix(ws):
    return sum(((-1) ** (i + 1) * ball(a) * (ball(a) / ball(b)).log()
                for i, (a, b) in enumerate(zip(ws[:-2], ws[1:-1]))), arb(0))


def log_moment_self(a):
    a = ball(a)
    return a * a * (a.log() / 2 - arb(1) / 4)


def log_moment(a):
    a = ball(a)
    return a * (a.log() - 1)


def integral_pair(ay, az, sa, by, bz, sb, delta):
    if sa:
        lhs = (log_moment_self(az) - log_moment_self(ay)) / sa
    else:
        lhs = ball(delta * ay) * ball(ay).log()
    if sb:
        lam = F(sa, sb)
        mu = ay - lam * by
        rhs = (ball(lam) * (log_moment_self(bz) - log_moment_self(by))
               + ball(mu) * (log_moment(bz) - log_moment(by))) / sb
    else:
        rhs = ball(delta * (ay + az) / 2) * ball(by).log()
    return lhs - rhs


def prefix_average(wy, wz, slopes, delta):
    return sum(((-1) ** (i + 1)
                * integral_pair(wy[i], wz[i], slopes[i],
                                wy[i + 1], wz[i + 1], slopes[i + 1], delta)
                for i in range(len(wy) - 2)), arb(0)) / ball(delta)


def exercise(digits, v, width, endpoint=False):
    j = len(digits)
    ps, qs = continuants(digits)
    p, q, pp, qp = ps[-1], qs[-1], ps[-2], qs[-2]
    inverse = lambda x: F(p * x + pp, q * x + qp)
    t1, t2 = inverse(v), F(p, q) if endpoint else inverse(v + width)
    y, z = sorted((t1, t2))
    delta = z - y
    ctx.prec = max(384, 16 * q.bit_length() + 192)
    check(delta > 0, 'positive_actual_gap')
    n0 = ceil(1 / (2 * delta))
    check(F(1, 2) <= n0 * delta < F(1, 2) + delta, 'literal_ceiling')
    wy, sy = weights(digits, y)
    wz, sz = weights(digits, z)
    wr, _ = weights(digits, F(p, q))
    check(all(w > 0 for w in wy[:-1] + wz[:-1]), 'positive_affine_prefix')
    check(wr[j] == F(1, q), 'rational_last_weight')
    check(all((q * w).denominator == 1 for w in wr[:j + 1]),
          'integer_rational_residuals')
    check(sum(qs[i] for i in range(j)) < q, 'denominator_sum')
    for k in range(9):
        t = y + delta * F(k, 8)
        # Rational convergent uses the affine extension, not canonical recursion.
        ws, slopes = weights(digits, t)
        for i in range(j):
            check(slopes[i] * ws[i + 1] - slopes[i + 1] * ws[i]
                  == (-1) ** (i + 1), 'unimodular_determinant')
            check(slopes[i] == (0 if i == 0 else (-1) ** (i - 1) * qs[i]),
                  'continuant_slope')
        a2 = [1 / (ws[i] * ws[i + 1] ** 2) for i in range(j)]
        second = sum((-1) ** (i + 1) * a2[i] for i in range(j))
        check(all(a <= b for a, b in zip(a2, a2[1:])), 'increasing_curvatures')
        check(0 < (-1) ** j * second <= a2[-1], 'alternating_curvature_sign')
        check(abs(second) <= 1 / ws[j] ** 3, 'depth_free_curvature_bound')
        third = sum((F(2 * qs[i + 1] * ws[i] - qs[i] * ws[i + 1],
                       ws[i] ** 2 * ws[i + 1] ** 3) for i in range(j)), F(0))
        raw_third = sum(((-1) ** (i + 1)
                         * (-slopes[i] / (ws[i] ** 2 * ws[i + 1] ** 2)
                            - 2 * slopes[i + 1] / (ws[i] * ws[i + 1] ** 3))
                         for i in range(j)), F(0))
        check(raw_third == third, 'third_derivative_algebra')
        check(third > 0, 'curvature_increases_on_cylinder')
        derivative = sum((ball(qs[i]) * (ball(ws[i]) / ball(ws[i + 1])).log()
                          + ball(1 / ws[i + 1]) for i in range(j)), arb(0))
        direct = sum(((-1) ** (i + 1)
                      * (slopes[i] * (ball(ws[i]) / ball(ws[i + 1])).log()
                         + slopes[i] - ball(ws[i] * F(slopes[i + 1], 1) / ws[i + 1]))
                      for i in range(j)), arb(0))
        check((derivative - direct).contains(0), 'independent_first_derivative_forms')
        check(derivative > 0, 'strict_prefix_monotonicity')
        if t != F(p, q):
            for cutoff in [n0, n0 + 1, 2 * n0 + 3]:
                ni = cutoff
                for i in range(j):
                    x = ws[i + 1] / ws[i]
                    check(0 < x < 1, 'actual_gauss_domain')
                    nnext = (ni * x).numerator // (ni * x).denominator
                    check(nnext >= 1, 'same_cutoff_reaches_prefix')
                    check(0 <= cutoff * ws[i + 1] - nnext < 4,
                          'actual_cutoff_defect')
                    ni = nnext
            # Reconstruct the same CF from floors, independently of affine recurrence.
            x = t
            for i in range(j):
                check(x == ws[i + 1] / ws[i], 'actual_gauss_equals_affine')
                a = (1 / x).numerator // (1 / x).denominator
                check(a == digits[i], 'actual_prefix_digits')
                x = 1 / x - a
    mean = prefix_average(wy, wz, sy, delta)
    py, pz = prefix(wy), prefix(wz)
    wm, _ = weights(digits, (y + z) / 2)
    pm = prefix(wm)
    check(py < mean < pz, 'mean_between_monotone_endpoints')
    curvature = max(1 / wy[j] ** 3, 1 / wz[j] ** 3)
    midpoint_gap = (-1) ** (j + 1) * (pm - mean)
    trapezoid_gap = (-1) ** (j + 1) * (mean - (py + pz) / 2)
    check(midpoint_gap > 0, 'midpoint_parity')
    check(trapezoid_gap > 0, 'trapezoid_parity')
    check(midpoint_gap < ball(curvature * delta ** 2 / 24), 'midpoint_error_constant')
    check(trapezoid_gap < ball(curvature * delta ** 2 / 12), 'trapezoid_error_constant')
    if j % 2:
        xi = wy[j + 1] / wy[j]
        u = F(qp, q)
        Q = q * (1 + u * xi)
        r = F(p, q)
        h = r - y
        check(h == xi / (q * Q), 'odd_physical_center_gap')
        check(Q == 1 / wy[j], 'actual_weight_at_left')
        M = q * ball(Q).log() + 4 * ball(Q)
        pr = prefix(wr)
        error = pr - mean
        check(error > 0, 'rational_center_upper_bound')
        check(error < M * ball(h - delta / 2), 'center_transport_mean_bound')
        coarse = ball(xi / q) * (ball(Q).log() / ball(1 + u * xi) + 4)
        check((M * ball(h) - coarse).contains(0), 'simplified_transport_identity')
        check(error < coarse, 'depth_free_rational_center_bound')
        center_slope = sum((ball(qs[i]) * (ball(wr[i]) / ball(wr[i + 1])).log()
                            + ball(1 / wr[i + 1]) for i in range(j)), arb(0))
        mu1 = h - delta / 2
        mu2 = h * h - h * delta + delta * delta / 3
        affine_remainder = pr - center_slope * ball(mu1) - mean
        remainder_bound = Q ** 3 * mu2 / 2
        C = q * mu1
        actual_C = (1 / (v + u) + (0 if endpoint else 1 / (v + width + u))) / (2 * q)
        check(C == actual_C, 'exact_scale_equals_mean_center_distance')
        check(mu2 <= h * mu1, 'center_second_moment_comparison')
        check(affine_remainder > 0, 'one_sided_center_tangent_remainder')
        check(affine_remainder < ball(remainder_bound), 'center_tangent_second_order_bound')
        center_curvature = -sum(((-1) ** (i + 1) / (wr[i] * wr[i + 1] ** 2)
                                for i in range(j)), F(0))
        left_curvature = -sum(((-1) ** (i + 1) / (wy[i] * wy[i + 1] ** 2)
                              for i in range(j)), F(0))
        check(affine_remainder > ball(center_curvature * mu2 / 2),
              'exact_center_curvature_lower_bound')
        check(affine_remainder < ball(left_curvature * mu2 / 2),
              'exact_left_curvature_upper_bound')
        check(remainder_bound <= xi * xi * (1 + u * xi) / (2 * q),
              'absolute_second_order_bound')
        check(remainder_bound / C <= xi * (1 + u * xi) ** 2 / 2,
              'width_free_normalized_remainder')
        check((center_slope * ball(mu1) / ball(C) - center_slope / q).contains(0),
              'center_drift_normalization')
        if digits[-1] == 1 and j >= 2:
            shortened = digits[:-2] + [digits[-2] + 1]
            wc, _ = weights(shortened, r)
            _, qc = continuants(shortened)
            dc = sum((ball(qc[i]) * (ball(wc[i]) / ball(wc[i + 1])).log()
                      + ball(1 / wc[i + 1]) for i in range(j - 1)), arb(0))
            check((pr - prefix(wc)).contains(0), 'shortened_value_agrees')
            check((center_slope - dc - q).contains(0), 'shortened_slope_differs_by_q')
    return {'digits': digits, 'q': str(q), 'parity': j % 2, 'endpoint_extension': endpoint}


def physical(input_root):
    source_path = input_root / 'r569/endpoint_phase.json'
    source = json.loads(source_path.read_text())['physical']
    qmin = int(source['qmin'])
    ctx.prec = 320
    # xi<=1/16; (log(q(1+xi))+4)/q decreases for q>=qmin.
    multiplier = (arb(17 * qmin).log() - arb(16).log() + 4) / qmin
    affine_multiplier = arb(17) / (32 * qmin)
    check(multiplier < arb('1.403e-1422'), 'original_band_symbolic_multiplier')
    check(affine_multiplier < arb('2.268e-1426'), 'original_band_second_order_multiplier')
    check(source['inputs_sha256']['r519/input.json']
          == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_physical_input')
    return {'r569_result_sha256': sha256(source_path.read_bytes()).hexdigest(),
            'inputs_sha256': source['inputs_sha256'], 'qmin': str(qmin),
            'prefix_error_multiplier': str(multiplier),
            'affine_remainder_multiplier': str(affine_multiplier),
            'normalized_remainder_multiplier': '289/512',
            'meaning': 'multiply by exp(-Tsharp); original phases and root existence unverified'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-root', type=Path, default=HERE.parent)
    parser.add_argument('--output', type=Path, default=HERE / 'prefix_supplier.json')
    args = parser.parse_args()
    rng = random.Random(570)
    fixtures = []
    banks = [[32], [33], [32, 1], [2, 3, 1], [2, 1, 1], [1, 1, 32]]
    banks += [[rng.randint(1, 9) for _ in range(j - 1)] + [rng.choice([1, 2, 7])]
              for j in range(3, 24) for _ in range(2)]
    for digits in banks:
        if continuants(digits)[1][-1] < 32:
            continue
        for endpoint in [False, True]:
            fixtures.append(exercise(digits, F(17), F(1, 8), endpoint))
    # A cutoff that does not reach j uses a different (saturated) logarithm.
    t = F(17, 32 * 17 + 1)
    check(t < 1 and int(t) == 0, 'small_cutoff_saturates_before_j')
    check(ball(1 / t).log() > 0, 'geometric_log_not_terminal_log_one')
    inherited = physical(args.input_root.resolve())
    result = {'scope': 'finite supporting checks; no Lean or physical-root acceptance',
              'source_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
              'assertions': dict(sorted(counts.items())), 'total_assertions': sum(counts.values()),
              'fixtures': fixtures, 'physical': inherited}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['scope', 'source_sha256', 'total_assertions']}))


if __name__ == '__main__':
    main()
