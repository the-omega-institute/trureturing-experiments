"""Replay the rational count grid and its RH cap without loading zero data."""

import argparse
from bisect import bisect_left
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import ceil

from flint import acb, arb, ctx, fmpq, fmpz


def ball(q):
    return arb(fmpq(q.numerator, q.denominator))


def rational(x):
    q = x.fmpq()
    return Fraction(int(q.p), int(q.q))


def bounds(x):
    return rational(x.lower()), rational(x.upper())


def theta(t, log_pi):
    return acb(arb(1) / 4, t / 2).lgamma().imag - t * log_pi / 2


def rounded_count(midpoint):
    # Both ties are assigned to the larger integer.
    denominator = 2**20
    code = (midpoint * denominator + Fraction(1, 2)) // 1
    return (code + denominator // 2) // denominator


def count_grid(T):
    a, b = T / 2, 3 * T
    columns = ceil((b - a) * ceil(T).bit_length())
    spacing = (b - a) / columns
    largest = max(5, int(fmpz(T.numerator // T.denominator).root(1000)))
    primes = [p for p in range(2, largest + 1) if fmpz(p).is_prime()]

    def constants():
        pi = arb.pi()
        return pi, pi.log(), [(arb(p).log(), arb(1) / arb(p).sqrt()) for p in primes]

    def grid_count(left, pi, log_pi, weights):
        t = ball(left)
        prime_sum = sum((t * log_p).sin() * weight for log_p, weight in weights)
        return 1 + (theta(t, log_pi) - prime_sum) / pi

    counts = []
    with ctx.workprec(128):
        initial = constants()
        for j in range(columns):
            left = a + j * spacing
            precision = 128
            while True:
                with ctx.workprec(precision):
                    data = initial if precision == 128 else constants()
                    count = grid_count(left, *data)
                    if count.rad() < arb(1) / 2**30:
                        counts.append(rounded_count(rational(count.mid())))
                        break
                precision *= 2
    digest = sha256("".join(f"{value}\n" for value in counts).encode("ascii"))
    return a, spacing, sorted(counts), primes, digest.hexdigest()


def smooth_residual(t, n):
    pi = arb.pi()
    return 1 + theta(ball(t), pi.log()) / pi - (arb(n) - arb(1) / 2)


def narrow_root(residual, low, high, tolerance):
    # Certify the initial strict bracket. Cap work precision here so an invalid
    # input at an endpoint fails with a useful diagnostic.
    with ctx.workprec(128):
        if not residual(low) < 0 or not residual(high) > 0:
            raise ValueError("the index needs a strict bracket within the grid")
    while high - low > tolerance:
        step = (high - low) / 3
        left, right = low + step, high - step
        precision = 128
        while True:
            with ctx.workprec(precision):
                for point in (left, right):
                    value = residual(point)
                    if value < 0:
                        low = point
                        break
                    if value > 0:
                        high = point
                        break
                else:
                    precision *= 2
                    continue
                break
    return low, high


def radius_bounds(T, epsilon, tolerance):
    precision = 128
    while True:
        with ctx.workprec(precision):
            radius = (arb.pi() / 2 + ball(epsilon)) / ball(T).log().log()
            lower, upper = bounds(radius)
            if upper - lower <= tolerance:
                return lower, upper
        precision *= 2


def project(x, low, high):
    return max(low, min(x, high))


def inner_window(gram, radius):
    gl, gu = gram
    rl, _ = radius
    return gu - rl, gl + rl


def explicit_rh_side(t, n, side):
    # Simonič, arXiv:2010.13307, Corollary 1.
    with ctx.workprec(128):
        point = ball(t)
        if not point > 2 * arb.pi():
            return False
        error = arb(24) * point.log() / (25 * point.log().log())
        pi = arb.pi()
        count = 1 + theta(point, pi.log()) / pi
        return count + error < n if side == "lower" else count - error > n - 1


def replay_grid(T, epsilon, first, last):
    a, spacing, counts, primes, digest = count_grid(T)
    bit_length = ceil(T).bit_length()
    tolerance = min(Fraction(1, 8 * bit_length**2), epsilon / (16 * bit_length))
    radius = radius_bounds(T, epsilon, tolerance)
    rows = []
    for n in range(first, last + 1):
        gram = narrow_root(lambda t: smooth_residual(t, n), a, 3 * T, tolerance)
        raw = a + spacing * bisect_left(counts, n)
        low, high = inner_window(gram, radius)
        if not low <= gram[0] <= gram[1] <= high:
            raise ArithmeticError("failed to enclose the entire Gram bracket")
        capped = project(raw, low, high)
        rows.append({
            "n": n,
            "gram": list(map(str, gram)),
            "raw": str(raw),
            "inner_window": [str(low), str(high)],
            "capped": str(capped),
            "changed": capped != raw,
            "closed_block_membership_certified": T <= gram[0] and gram[1] <= 2 * T,
            "pointwise_bound_certified_by_explicit_rh_bound": (
                explicit_rh_side(low, n, "lower") and explicit_rh_side(high, n, "upper")
            ),
        })
    return {"T": str(T), "epsilon": str(epsilon), "primes": primes,
            "grid_rows": len(counts), "count_sha256": digest,
            "radius": list(map(str, radius)), "rows": rows}


def self_test():
    # An exact zero at the first trisection point cannot block the next point.
    root = Fraction(1, 3)
    bracket = narrow_root(lambda t: ball(t - root), Fraction(0), Fraction(1), Fraction(1, 400))
    assert bracket[0] < root < bracket[1]
    assert bracket[1] - bracket[0] <= Fraction(1, 400)
    assert rounded_count(Fraction(-3, 2)) == -1
    assert rounded_count(Fraction(3, 2)) == 2
    assert rounded_count(Fraction(3, 2) - Fraction(1, 2**22)) == 2
    assert rounded_count(Fraction(3, 2) - Fraction(1, 2**20)) == 1

    # Right-closed absolute count at a multiple zero, and ties in the grid.
    synthetic = [Fraction(5), Fraction(7), Fraction(7), Fraction(7), Fraction(8)]
    x = Fraction(7)
    left = sum(t < x for t in synthetic)
    right = sum(t <= x for t in synthetic)
    assert list(range(left + 1, right + 1)) == [2, 3, 4]
    assert bisect_left(sorted([7, 6, 5, 7, 8]), 7) == 2
    assert max(abs(n - Fraction(1, 2) - Fraction(5, 2))
               for n in range(left + 1, right + 1)) == 1

    positions = [Fraction(k, 4) for k in range(-12, 13)]
    tests = 0
    for lo, hi, target, raw in product(positions, repeat=4):
        if lo <= target <= hi:
            result = project(raw, lo, hi)
            assert abs(result - target)**2 + abs(result - raw)**2 <= abs(raw - target)**2
            assert lo <= result <= hi
            tests += 1

    gram_lo, gram_hi = Fraction(99, 100), Fraction(101, 100)
    radius_lo, radius_hi = Fraction(49, 100), Fraction(51, 100)
    lo, hi = inner_window((gram_lo, gram_hi), (radius_lo, radius_hi))
    assert (lo, hi) == (Fraction(13, 25), Fraction(37, 25))
    assert [project(Fraction(k, 4), lo, hi) for k in (1, 4, 8)] == [lo, 1, hi]
    # Unit-speed phase on a local chart. The same hull and reference point
    # certify the first event, while the second event cuts through the hull.
    reference = (lo + hi) / 2
    hull_radius = hi - reference
    assert min(reference, 2 - reference) > hull_radius
    assert abs(reference - 1) <= hull_radius
    print(json.dumps({"synthetic_projection_cases": tests, "synthetic_checks": "passed"}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--T", type=Fraction, default=Fraction(128))
    parser.add_argument("--epsilon", type=Fraction, default=Fraction(1, 8))
    parser.add_argument("--indices", type=int, nargs=2, default=(46, 58))
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without Python optimization")
    if args.self_test:
        self_test()
        return
    first, last = args.indices
    if args.T < 32 or args.epsilon <= 0 or not 1 <= first <= last:
        parser.error("require T >= 32, epsilon > 0, and 1 <= first <= last")
    print(json.dumps(replay_grid(args.T, args.epsilon, first, last), sort_keys=True))


if __name__ == "__main__":
    main()
