"""Reproduce the depth-79 terminal-gate-62 Robin threshold switch with python-flint 0.9.0."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz

blueprint = run_path(str(Path(__file__).with_name("blueprint-eight-state-recovery.py")))
DEPTH, GATE = 79, 62
MODULUS = 21 * 63**6
CUTOFF = 20000


def passing_masks():
    weights = [21 * pow(64, j + 1, MODULUS) % MODULUS for j in range(DEPTH)]
    target = (-pow(64, DEPTH + 1, MODULUS) - GATE) % MODULUS
    # Reduce N modulo 21*63. The number of corners is -3*(t+1)-3 modulo 63.
    sizes = [k for k in range(DEPTH + 1) if (k + 3 * (DEPTH + 1) + 3) % 63 == 0]
    assert sizes == [9, 72]
    for size in sizes:
        complement = size > DEPTH // 2
        length = DEPTH - size if complement else size
        goal = (sum(weights) - target) % MODULUS if complement else target
        half = length // 2
        # The median selected position divides each odd-sized subset uniquely.
        for middle in range(half, DEPTH - half):
            left, right = range(middle), range(middle + 1, DEPTH)
            if len(left) > len(right):
                left, right = right, left
            lookup = {}
            for group in combinations(left, half):
                residue = sum(weights[i] for i in group) % MODULUS
                lookup.setdefault(residue, []).append(group)
            for group in combinations(right, half):
                needed = (goal - weights[middle] - sum(weights[i] for i in group)) % MODULUS
                for match in lookup.get(needed, ()):
                    mask = sum(1 << i for i in (middle, *group, *match))
                    yield (1 << DEPTH) - 1 - mask if complement else mask


def margin_at_minimum(address, primes):
    assert address % 4 == 2
    rem = address // 2
    abundance = Fraction(1)
    for p in primes:
        if rem % p:
            continue
        power = 1
        while rem % p == 0:
            rem //= p
            power *= p
        abundance *= Fraction(p * power - 1, (p - 1) * power)
    low = arb(abundance.numerator) / abundance.denominator
    # Each prime dividing rem exceeds CUTOFF. Bound its contribution to log D
    # by 1/CUTOFF and the number of prime divisors by log(rem)/log(CUTOFF).
    high = low * (arb(rem).log() / (CUTOFF * arb(CUTOFF).log())).exp()
    c = arb.const_euler().exp()
    reference = [c * arb(address * 64**j).log().log() for j in range(4)]
    # R(N)>R(64N), R(64^2 N)>R(64N). From j=3 on use the limiting odd-part
    # abundance and the monotone reference term as a uniform lower difference.
    assert low * 63 / 128 > reference[1] - reference[0]
    assert high * 63 / 8192 < reference[2] - reference[1]
    assert high / 128 < reference[3] - reference[1]
    return reference[1] - (arb(255) / 128) * high, reference[1] - (arb(255) / 128) * low


def main():
    ctx.prec = 1000
    primes = [i for i in range(3, CUTOFF + 1, 2) if fmpz(i).is_prime()]
    masks = sorted(passing_masks())
    assert len(masks) == len(set(masks)) == 180
    assert sum(m.bit_count() == 9 for m in masks) == 179
    thresholds = (arb(6), arb(31) / 5)
    counts = [[0, 0] for _ in thresholds]
    totals = [arb(0) for _ in thresholds]
    for mask in masks:
        cell, address = blueprint["ROOT"], 1
        for j in reversed(range(DEPTH)):
            digit = 21 * ((mask >> j) & 1)
            cell = blueprint["frame"](cell, digit)
            address = 64 * address + digit
        address = 64 * address + GATE
        assert address % MODULUS == 0
        lo, hi = margin_at_minimum(address, primes)
        _, moment = blueprint["geometry"]["effect"](blueprint["frame"](cell, GATE))
        signed = moment[1] - moment[2]
        positive = mask.bit_count() == 72
        assert signed > 0 if positive else signed < 0
        for i, theta in enumerate(thresholds):
            if hi < theta:
                counts[i][int(positive)] += 1
                totals[i] += signed
            else:
                assert lo > theta
    assert counts == [[33, 0], [34, 1]]
    assert totals[0] < 0 < totals[1]
    print("All 180 rays attain their unique minimum at 64N.")
    for theta, count, total in zip(thresholds, counts, totals):
        print(f"threshold {theta.str(4)}, negative/positive counts {count}, transverse moment {total.str(12)}")


if __name__ == "__main__":
    main()
