"""Outward rational bounds on the first entangling time of two quadrupoles."""
from fractions import Fraction as Q
from math import factorial, isqrt

from tt_five_quadrupoles import DERIVATIVES, POLYNOMIALS

SCALE = 1 << 60


def ceil_div(n, d):
    return -(-n // d)


def root_bounds(x):
    lower = isqrt((x.numerator * SCALE ** 2) // x.denominator)
    return Q(lower, SCALE), Q(lower + 1, SCALE)


def scaled_bessel_bound(p, left, right):
    """Bound |4^p p! J_p(x/2)/x^p| throughout the cell."""
    mid = (left + right) / 2
    v = (mid / 4) ** 2
    term_lo = term_hi = low = high = SCALE
    for j in range(1, 23):
        denominator = v.denominator * j * (p + j)
        term_lo = term_lo * v.numerator // denominator
        term_hi = ceil_div(term_hi * v.numerator, denominator)
        if j % 2:
            low -= term_hi
            high -= term_lo
        else:
            low += term_lo
            high += term_hi
    # The signed series now alternates in decreasing magnitudes.
    assert v < 23 * (p + 23)
    remainder = ceil_div(term_hi * v.numerator, v.denominator * 23 * (p + 23))
    at_mid = Q(max(abs(low - remainder), abs(high)), SCALE)
    return min(1, at_mid + right * (right - left) / (16 * (p + 1)))


def density_bounds(left, right, last=18):
    """Diagonal of the complete parity projection divided by x^5."""
    sums = [Q(0), Q(0)]
    for p in range(3, last + 1):
        value = scaled_bessel_bound(p, left, right)
        factor = 2 * p * right ** (2 * p - 6) / (4 ** p * factorial(p)) ** 2
        sums[(p - 3) % 2] += factor * value ** 2
    p = last + 1
    ratio = right ** 2 / (16 * p * (p + 1))
    assert ratio < 1
    tail = 2 * p * right ** (2 * p - 6) / (4 ** p * factorial(p)) ** 2 / (1 - ratio)
    return [s + tail for s in sums]


def excess_bound(m, ell, offset, left, right):
    # POLYNOMIALS has constant -16 from the monochromatic threshold.
    # The remaining coefficients a_j give 16 |Z_m(y)|^2 = sum a_j/y^(2j).
    upper = sum(c * (ell * (right if c >= 0 else left)) ** (10 - 2 * j)
                for j, c in enumerate(POLYNOMIALS[m][1:], start=1))
    amp = root_bounds(upper)[1] / (4 * ell ** 5)
    return max(0, amp - offset * left ** 5)


def all_waveforms(ell=Q(11, 25), bins_per_unit=200):
    edge = 20
    offsets = (Q(15, 100), Q(17, 100), Q(46, 100))
    totals = [[0, 0] for _ in offsets]
    for m, derivatives in enumerate(DERIVATIVES):
        majorant = Q(5, 4) * sum(abs(c) / (ell * edge) ** (j + 1)
                                for j, c in enumerate(derivatives))
        assert majorant < offsets[m]
    for i in range(edge * bins_per_unit):
        left, right = Q(i, bins_per_unit), Q(i + 1, bins_per_unit)
        excess = [excess_bound(m, ell, r, left, right) for m, r in enumerate(offsets)]
        if any(excess):
            for parity, density in enumerate(density_bounds(left, right)):
                for m, weight in enumerate(excess):
                    contribution = density * weight / bins_per_unit
                    totals[m][parity] += ceil_div(contribution.numerator * SCALE, contribution.denominator)
    return [[r + Q(total, SCALE) for total in row] for r, row in zip(offsets, totals)]


def interval_product(a, b):
    vals = [x * y for x in a for y in b]
    return min(vals), max(vals)


def pulse(left, right):
    endpoints = [4 * x * (1 - x) for x in (left, right)]
    lo = min(endpoints)
    hi = Q(1) if left <= Q(1, 2) <= right else max(endpoints)
    three_halves = lo * root_bounds(lo)[0], hi * root_bounds(hi)[1]
    value = lo * three_halves[0], hi * three_halves[1]
    slope = interval_product((10 * (1 - 2 * right), 10 * (1 - 2 * left)), three_halves)
    return value, slope


def axial_pulse(ell=Q(83, 200), bins=4096):
    step = (1 - ell) / bins
    lo = hi = Q(0)
    for i in range(bins):
        left, right = i * step, (i + 1) * step
        f, df = pulse(left, right)
        g, dg = pulse(left + ell, right + ell)
        second = interval_product(df, dg)
        first = interval_product(f, dg)
        value = interval_product(f, g)
        lo += -12 * second[1] / ell ** 3 - 36 * first[1] / ell ** 4 + 36 * value[0] / ell ** 5
        hi += -12 * second[0] / ell ** 3 - 36 * first[0] / ell ** 4 + 36 * value[1] / ell ** 5
    assert lo > 0
    return lo * step / (480 * Q(22, 7)), hi * step / (480 * Q(223, 71))


if __name__ == '__main__':
    for m, bounds in enumerate(all_waveforms()):
        assert max(bounds) < 1
        print(f"|m|={m} even/odd upper bounds (millionths, rounded up):",
              *[ceil_div(b.numerator * 10**6, b.denominator) for b in bounds])
    lower, upper = axial_pulse()
    assert lower > 1
    print("axial K interval (millionths, rounded out):",
          lower.numerator * 10**6 // lower.denominator, ceil_div(upper.numerator * 10**6, upper.denominator))
