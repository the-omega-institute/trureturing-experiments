"""Optimal assignment of five independently biased bits to two calibrated count rules.

Run from the replay directory with python-flint 0.9.0 and
    python3 native-binary-decisions/shell_triangle_count_bias.py .
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

from flint import arb
import shell_triangle_residue_bernstein as calibration


TMAX = Fraction(4, 10000)
MAX_ORDINATE_INDEX = 16384


def refine_ordinate_tail():
    """Integrate more discrete atoms directly and remove them from the residual moments."""
    for first in range(len(calibration.atoms) + 1, MAX_ORDINATE_INDEX + 1, 256):
        count = min(256, MAX_ORDINATE_INDEX + 1 - first)
        for zero in calibration.acb.zeta_zeros(first, count):
            angle = calibration.freq * zero.imag
            weight = 1 / (zero.imag**2 * calibration.mass)
            cosines = [(k * angle).cos() for k in range(calibration.K + 1)]
            for k, cosine in enumerate(cosines):
                calibration.mu[k] -= weight * cosine
            u = calibration.C * cosines[1]
            values = [sum(a * b for a, b in zip(row, cosines)) / 10**17
                      for row in (calibration.up, calibration.charm, calibration.strange)]
            signed_cp = calibration.horner(calibration.P, u) * (
                (1-u*u) / calibration.horner(calibration.D, u)).sqrt()
            values.append(signed_cp)
            centered = [v-center for v, center in zip(values, calibration.centers)]
            calibration.atoms.append((weight, (1+u)/2, centered))
    assert len(calibration.atoms) == MAX_ORDINATE_INDEX and calibration.mu[0] > 0
    calibration.read.cache_clear()


def arm(length, count):
    def weight(p):
        return p ** (length-count) * (1-p) ** count

    grid = [weight(p) for p, _ in calibration.data]
    atoms = sum(prior * weight(p) for prior, p, _ in calibration.atoms)
    rate = comb(length, count) * (calibration.Fourier(grid, length) + atoms)
    assert rate > 0
    return rate, calibration.read(length-count, count, True)


def mixing_window():
    rate_a, long_arm = arm(3008, 18)
    rate_b, short_arm = arm(2978, 17)
    lows, highs = {}, {}
    for j, (lo, hi) in enumerate(calibration.limits):
        margins = [(rate_a * (long_arm[j]-lo), rate_b * (short_arm[j]-lo)),
                   (rate_a * (hi-long_arm[j]), rate_b * (hi-short_arm[j]))]
        for side, (x, y) in enumerate(margins):
            # q selects the short arm. Its unnormalized passing margin is (1-q)*x+q*y.
            if x > 0 and y > 0:
                continue
            assert (x < 0 and y > 0) or (x > 0 and y < 0)
            (lows if x < 0 else highs)[j, side] = x / (x-y)
    lower = lows.pop((0, 1))
    upper = highs.pop((3, 0))
    assert all(v < lower for v in lows.values()) and all(v > upper for v in highs.values())
    return lower, upper


def coefficients(distance):
    """32 times one word's probability at a corner, in t=2*delta."""
    return tuple(sum((-1)**j * comb(distance, j) * comb(5-distance, k-j)
                     for j in range(distance+1) if 0 <= k-j <= 5-distance)
                 for k in range(6))


def diff(a, b):
    return tuple(x-y for x, y in zip(a, b))


def value(a, t):
    v = 0
    for k in reversed(a):
        v = v*t + k
    return v


def positive_on_interval(a):
    """The leading nonzero term dominates all later terms on (0,TMAX]."""
    for k,c in enumerate(a):
        if c:
            tail = sum(abs(v)*TMAX**j for j,v in enumerate(a[k+1:], 1))
            return c > tail
    return False


def all_profiles():
    histogram = Counter()
    classes = {}
    for words in combinations(range(32),3):
        distances = tuple(sorted((u^v).bit_count() for u,v in combinations(words,2)))
        profiles = frozenset(tuple(sorted((v^w).bit_count() for w in words)) for v in range(32))
        assert distances not in classes or classes[distances] == profiles
        classes[distances] = profiles
        histogram[distances] += 1
    assert sum(histogram.values()) == comb(32,3) == 4960
    assert len(classes) == 10
    return classes


def best_code():
    c = [coefficients(d) for d in range(6)]
    extrema = {}
    for shape, profiles in all_profiles().items():
        polynomials = {tuple(map(sum, zip(*(c[d] for d in p)))) for p in profiles}
        ordered = sorted(polynomials, key=lambda a: value(a, TMAX))
        low, high = ordered[0], ordered[-1]
        assert all(p==low or positive_on_interval(diff(p,low)) for p in ordered)
        assert all(p==high or positive_on_interval(diff(high,p)) for p in ordered)
        extrema[shape] = low, high
    winner = (1,4,5)
    low, high = extrema[winner]
    assert all(positive_on_interval(diff(low, pair[0])) for shape,pair in extrema.items() if shape!=winner)
    # Translation sends one endpoint to zero. For this distance triple the two
    # endpoints at distance five are opposite, and the third is adjacent to one of them.
    # Hence all winning triples differ only by a permutation and flips of the coordinates.
    assert positive_on_interval(tuple(-i*low[i] for i in range(1,6)))
    return low, high



def ball(x):
    return arb(x.numerator) / x.denominator


def main():
    refine_ordinate_tail()
    lower, upper = mixing_window()
    assert arb("0.0937006") < lower < arb("0.0937100")
    assert arb("0.0938095") < upper < arb("0.0938200")
    # A parity-uniform law is four-wise independent. Its atom weights are 1/16,
    # and no integer multiple of 1/16 is in the admissible interval.
    assert arb(1)/16 < lower < arb(3)/32 < upper < arb(2)/16
    low, high = best_code()
    assert low == (3, -5, 14, -10, -1, -1)
    assert high == (3, 5, 14, 10, -1, 1)
    inner = Fraction(1282, 10**7)
    outer = Fraction(1582, 10**7)
    assert 0 < 2*inner < 2*outer < TMAX
    assert ball(value(low, 2*outer)/32) < lower < ball(value(low, 2*inner)/32)
    # Since the boxes are nested the upper envelope stays in range up to outer.
    assert ball(value(high, 2*outer)/32) < upper
    print("lower mixing threshold", lower.lower().str(18), lower.upper().str(18))
    print("upper mixing threshold", upper.lower().str(18), upper.upper().str(18))
    print("unique optimal Hamming distances", (1, 4, 5))
    print("critical independent-coordinate bias strictly between", inner, outer)


if __name__ == "__main__":
    main()
