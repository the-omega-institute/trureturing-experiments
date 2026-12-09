"""Finite controls for a uniform rational-center Wilton slope supplier.

Exact Euclidean data and directed Arb arithmetic; no Lean or root acceptance.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'r570'))
import prefix_supplier as old

counts = Counter()


def check(p, label):
    if not bool(p):
        raise AssertionError(label)
    counts[label] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def rational_data(ds):
    ps, qs = [1, 0], [0, 1]
    for a in ds:
        ps.append(a * ps[-1] + ps[-2])
        qs.append(a * qs[-1] + qs[-2])
    p, q = ps[-1], qs[-1]
    rs = [q, p]
    for a in ds:
        rs.append(rs[-2] - a * rs[-1])
    return p, q, qs, rs


def slope(ds):
    _, q, qs, rs = rational_data(ds)
    logs = sum((ball(F(qs[i], q)) * (ball(rs[i]) / rs[i + 1]).log()
                for i in range(len(ds))), arb(0))
    recips = sum((F(1, rs[i + 1]) for i in range(len(ds))), F(0))
    return logs + ball(recips)


def fixture(ds):
    p, q, qs, rs = rational_data(ds)
    j = len(ds)
    check(rs[j] == 1 and rs[j + 1] == 0, 'terminal_exact_residual')
    recip = F(0)
    logs = arb(0)
    majorant = F(0)
    for i in range(j):
        a, b = rs[i], rs[i + 1]
        check(q == qs[i + 1] * a + qs[i] * b, 'correlated_continuant_identity')
        check(qs[i + 1] >= qs[i], 'nondecreasing_denominators')
        check(qs[i] * (a + b) <= q, 'coefficient_majorant')
        check(a >= b >= 1, 'ordered_positive_residuals')
        term = ball(F(qs[i], q)) * (ball(a) / b).log()
        bound = F(1, 2) * (F(1, b) - F(1, a))
        if a == b or qs[i] == 0:
            check(term.contains(0), 'zero_log_or_coefficient')
        else:
            check(term < ball(bound), 'strict_log_term_majorant')
        logs += term
        majorant += bound
        recip += F(1, b)
    check(majorant == F(1, 2) * (1 - F(1, q)), 'telescoped_log_majorant')
    if logs.is_zero():
        check(majorant >= 0, 'zero_log_sum_boundary')
    else:
        check(logs < ball(majorant), 'total_log_sum_majorant')
    rev = list(reversed(rs[1:j + 1]))
    fib = [1, 1]
    for _ in range(j):
        fib.append(fib[-1] + fib[-2])
    for i, r in enumerate(rev):
        check(r >= fib[i], 'reverse_fibonacci_growth')
    check(recip < F(209, 60), 'uniform_reciprocal_sum')
    d = logs + ball(recip)
    check(d < ball(F(239, 60)), 'uniform_center_slope')
    if j == 1:
        check(d.contains(1), 'one_digit_exact_slope')
    else:
        check(d > 1, 'strict_lower_slope')
    if ds[-1] >= 2:
        extension = ds[:-1] + (ds[-1] - 1, 1)
        check((slope(extension) - d).contains(1), 'terminal_extension_slope_one')
        check(d < ball(F(179, 60)), 'canonical_slope_bound')
    return d


def original_interval(ds, v, width):
    j = len(ds)
    p, q, qs, _ = rational_data(ds)
    ctx.prec = max(384, 16 * q.bit_length() + 192)
    y = F(p * v + old.continuants(ds)[0][-2], q * v + qs[-2])
    z = F(p * (v + width) + old.continuants(ds)[0][-2], q * (v + width) + qs[-2])
    check(j % 2 == 1 and y < z < F(p, q), 'odd_same_side_interval')
    delta = z - y
    n0 = old.ceil(1 / (2 * delta))
    wy, sy = old.weights(ds, y)
    wz, _ = old.weights(ds, z)
    wr, _ = old.weights(ds, F(p, q))
    c = q * (F(p, q) - (y + z) / 2)
    xi, u = 1 / v, F(qs[-2], q)
    normalized_error = xi * (1 + u * xi) ** 2 / 2
    pstar = old.prefix(wr)
    pmean = old.prefix_average(wy, wz, sy, delta)
    d = slope(ds)
    e = pstar - d * ball(c) - pmean
    check(e > 0, 'signed_actual_interval_remainder')
    check(e < ball(c * normalized_error), 'normalized_actual_interval_remainder')
    check(pstar - pmean > ball(c), 'center_drift_lower_bound')
    check(pstar - pmean < ball(c * (F(239, 60) + normalized_error)),
          'center_drift_uniform_upper_bound')
    # Directly reproduce stopped recursion at one literal N throughout the interval.
    for k in range(5):
        t = y + delta * F(k, 4)
        x, w, n, total = t, F(1), n0, arb(0)
        for i, a in enumerate(ds):
            nextn = (n * x).numerator // (n * x).denominator
            check(nextn >= 1, 'actual_cutoff_reaches_prefix')
            check((1 / x).numerator // (1 / x).denominator == a,
                  'actual_cylinder_digit')
            total += (-1) ** (i + 1) * ball(w) * (1 / ball(x)).log()
            n, w, x = nextn, w * x, 1 / x - a
        check((total - old.prefix(old.weights(ds, t)[0])).contains(0),
              'actual_stopped_prefix_equals_affine')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=HERE / 'center_slope.json')
    args = parser.parse_args()
    ctx.prec = 256
    words = {tuple(ds) for j in range(1, 7) for ds in product(range(1, 4), repeat=j)}
    for j in [7, 9, 16, 31, 101]:
        words.add((1,) * j)
        words.add((2,) + (1,) * (j - 1))
    rng = random.Random(571)
    for _ in range(240):
        words.add(tuple(rng.randint(1, 40) for _ in range(rng.randint(1, 45))))
    maxd, maxword = arb(0), ()
    for ds in sorted(words):
        d = fixture(ds)
        if d > maxd:
            maxd, maxword = d, ds
    counter = slope((1,) * 9)
    check(counter > ball(F(7, 2)), 'seven_halves_false_even_for_odd_q55')
    for ds in [(32,), (1,) * 9, (1, 2, 1), (2, 3, 4, 5, 1), (3,) * 11]:
        for v, width in [(F(65, 4), F(1, 8)), (F(1000, 3), F(7, 3)),
                         (F(1000000, 7), F(13, 7))]:
            original_interval(ds, v, width)
    physical = json.loads((HERE.parent / 'r570/prefix_supplier.json').read_text())
    qmin = int(physical['physical']['qmin'])
    ctx.prec = 320
    multiplier = ball(F(239, 60) + F(289, 8192)) / qmin
    check(multiplier < arb('1.716e-1425'), 'original_symbolic_uniform_multiplier')
    check(arb(physical['physical']['prefix_error_multiplier']) / multiplier > 800,
          'original_symbolic_improvement_above_800')
    expected = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    check(sha256((HERE.parent / 'r519/input.json').read_bytes()).hexdigest() == expected,
          'unchanged_original_input')
    result = {
        'scope': 'finite supporting controls; written universal proof; no Lean or original roots',
        'source_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
        'r570_source_sha256': sha256(Path(old.__file__).read_bytes()).hexdigest(),
        'r570_result_sha256': sha256((HERE.parent / 'r570/prefix_supplier.json').read_bytes()).hexdigest(),
        'word_count': len(words), 'assertions': dict(sorted(counts.items())),
        'total_assertions': sum(counts.values()),
        'largest_observed_slope': str(maxd), 'maximizing_observed_word': maxword,
        'odd_q55_counterexample_to_seven_halves': str(counter),
        'uniform_slope_upper': '239/60', 'canonical_slope_upper': '179/60',
        'original_prefix_multiplier': str(multiplier),
        'multiplier_meaning': 'multiply by exp(-Tsharp), not an actual acquired root enclosure',
    }
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['source_sha256', 'word_count', 'total_assertions']}))


if __name__ == '__main__':
    main()
