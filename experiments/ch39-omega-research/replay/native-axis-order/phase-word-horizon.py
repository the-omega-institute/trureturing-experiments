# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check interval discrepancies and native axis-word laws from positive zeta ordinates."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import accumulate, combinations, pairwise
from math import comb


def compositions(total, count):
    for dividers in combinations(range(1, total), count - 1):
        yield tuple(right - left for left, right in pairwise((0, *dividers, total)))


def cyclic_run_value(widths, budget):
    """Maximize the deficit over all unions of whole cells, using one excluded cell as a cut."""
    best = 0
    for excluded in range(len(widths)):
        line = widths[excluded + 1:] + widths[:excluded]
        prefix = [0, *accumulate(line)]
        optimum = [0]
        for end in range(1, len(line) + 1):
            run = max(optimum[max(0, start - 1)] + min(budget, prefix[end] - prefix[start])
                      for start in range(end))
            optimum.append(max(optimum[-1], run))
        best = max(best, optimum[-1])
    return best


def verify_range_formula():
    comparisons = 0
    for total in range(2, 9):
        for count in range(1, min(5, total) + 1):
            alternatives = [tuple(m - 1 for m in row) for row in compositions(total + count, count)]
            for widths in compositions(total, count):
                bounds = [0] * (total + 1)
                for mass in alternatives:
                    changes = [q - p for q, p in zip(mass, widths)]
                    cumulative = [0, *accumulate(changes)]
                    spread = max(cumulative) - min(cumulative)
                    deficit = sum(max(0, -x) for x in changes)
                    bounds[spread] = max(bounds[spread], deficit)
                for budget, expected in enumerate(accumulate(bounds, max)):
                    assert cyclic_run_value(widths, budget) == expected
                    comparisons += 1
    return comparisons


def seed_bins(count, depth):
    from flint import acb, arb, ctx

    ctx.prec = 144
    phases = []
    for index in range(1, count + 1):
        height = acb.zeta_zero(index).imag
        x = height * arb(2).log() / (2 * arb.pi())
        whole = x.floor().unique_fmpz()
        assert whole is not None
        phases.append(x - whole)
    phases.sort()
    assert phases[0] > 0 and phases[-1] < 1 and all(x < y for x, y in pairwise(phases))
    pos = reduce(arb.max, (arb(i + 1) / count - x for i, x in enumerate(phases)))
    neg = reduce(arb.max, (x - arb(i) / count for i, x in enumerate(phases)))
    bins = [(x * (6 * 4**depth)).floor().unique_fmpz() for x in phases]
    assert all(v is not None for v in bins)
    return pos + neg, [int(v) for v in bins]


def sampled_words(bins, depth):
    """Six initial ordered pairs followed by default returns and probability-1/4 switches."""
    counts = [Counter() for _ in range(depth + 1)]
    for v in bins:
        width = 4**depth
        pair, rem = divmod(v, width)
        word = switches = 0
        counts[0][pair, word, switches] += 1
        for step in range(1, depth + 1):
            assert width % 4 == 0
            split = 3 * (width // 4)
            switch = rem >= split
            if switch:
                rem -= split
                width -= split
            else:
                width = split
            switches += switch
            word = 2 * word + switch
            counts[step][pair, word, switches] += 1
    return counts


def envelope(depth, discrepancy):
    return sum(6 * comb(depth, b) * min(discrepancy, Fraction(3**(depth-b), 6 * 4**depth))
               for b in range(depth+1))


if __name__ == "__main__":
    print("Cyclic partition, grid measure and budget comparisons:", verify_range_formula())
    N, depth = 384, 12
    discrepancy, bins = seed_bins(N, depth)
    print("First", N, "positive ordinates, prime 2 circular discrepancy:", discrepancy.str(20))
    denom = 10**9
    upper = (discrepancy * denom).ceil().unique_fmpz()
    assert upper is not None
    for k, observed in enumerate(sampled_words(bins, depth)):
        mass = lambda b: Fraction(3**(k-b), 6 * 4**k)
        tv = 1 - sum(min(Fraction(c, N), mass(b)) for (_, _, b), c in observed.items())
        bound = min(1, envelope(k, Fraction(int(upper), denom)))
        if k <= 4:
            # Each ideal width has denominator 6*4**k in lexicographic decision order.
            weights = [3**(k - word.bit_count()) * denom for _ in range(6)
                       for word in range(2**k)]
            unit = 6 * 4**k
            sharp_upper = Fraction(cyclic_run_value(weights, int(upper) * unit), denom * unit)
            assert sharp_upper <= bound
            bound = sharp_upper
        assert tv <= bound
        if k in (0, 2, 4, 6, 8, 10, 12):
            print(k, len(observed), f"{tv.numerator}/{tv.denominator}", float(tv), float(bound))
