#!/usr/bin/env python3
"""Certify six binary A4 determinant ratios from public rational angle boxes."""

from fractions import Fraction
from math import ceil, floor


# In increasing |d| order. L, M, O denote the low, middle, and outer branches.
ANGLES = (
    ("L+", 11261467729, "2.210681e-9", "2.210682e-9"),
    ("L-", 17407131733, "-2.221625e-9", "-2.221624e-9"),
    ("M+", 8533062591, "6.812833e-9", "6.812835e-9"),
    ("M-", 9246927185, "-6.815135e-9", "-6.815133e-9"),
    ("O-", 1665780304, "-9.33795355399e-8", "-9.33795355397e-8"),
    ("O+", 2852211511, "9.34152325953e-8", "9.34152325955e-8"),
)
M_KK = 2 * 10**16
HEAVY = Fraction(10**9, M_KK)**2
# q=6Y, complex multiplicity, and squared mass in units of M_KK^2.
ROWS = (
    (1, 60, HEAVY),
    (-4, 27, HEAVY),
    (2, 27, HEAVY),
    (-3, 30, HEAVY),
    (6, 9, HEAVY),
    (1, 12, 0),
    (-4, 3, 0),
)
SCALE = 10**36


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def enclose(lower, upper):
    return floor(lower * SCALE), ceil(upper * SCALE)


def atan_bounds(inverse, terms):
    partial = sum(
        Fraction((-1)**j, (2*j + 1) * inverse**(2*j + 1))
        for j in range(terms)
    )
    next_partial = partial + Fraction(
        (-1)**terms, (2*terms + 1) * inverse**(2*terms + 1)
    )
    return min(partial, next_partial), max(partial, next_partial)


def charge_bounds(d_lo, d_hi, charge, pi_bounds):
    pi_lo, pi_hi = pi_bounds
    x_lo = 2 * abs(charge) * pi_lo * d_lo
    x_hi = 2 * abs(charge) * pi_hi * d_hi
    require(0 < x_lo < x_hi < 1, "Taylor interval")
    lower = x_lo**2 - x_hi**4 / 12
    upper = x_hi**2 - x_lo**4 / 12 + x_hi**6 / 360
    lo, hi = enclose(lower, upper)
    return Fraction(lo, SCALE), Fraction(hi, SCALE)


def angle_factors(h, v):
    """The angle-dependent part of the determinant of one sixteen-mode row."""
    return (h*(h + 8) + 4*v) * ((h + 8)*(h + 16) + 4*v)**3


def ratio_bounds(near, far, shift):
    """Enclose the full product, rounded outward after each multiplication."""
    lower = upper = SCALE
    for (charge, multiplicity, mass_sq), left, right in zip(ROWS, near, far, strict=True):
        h = shift + mass_sq
        row_lo, row_hi = enclose(
            angle_factors(h, right[0]) / angle_factors(h, left[1]),
            angle_factors(h, right[1]) / angle_factors(h, left[0]),
        )
        require(row_lo > SCALE and row_hi >= row_lo, f"strict row order for q={charge}")
        for _ in range(multiplicity):
            lower = lower * row_lo // SCALE
            upper = (upper * row_hi + SCALE - 1) // SCALE
    return Fraction(lower, SCALE), Fraction(upper, SCALE)


def leading_coefficient(near, far):
    rows = zip(ROWS, near, far, strict=True)
    terms = [
        (16 * count * (right[0] - left[1]), 16 * count * (right[1] - left[0]))
        for (_, count, _), left, right in rows
    ]
    return sum(term[0] for term in terms), sum(term[1] for term in terms)


def scientific(bounds, digits=7):
    lower, upper = bounds
    require(0 < lower < upper, "positive interval")
    exponent = len(str(lower.numerator)) - len(str(lower.denominator))
    if lower < Fraction(10)**exponent:
        exponent -= 1
    unit = Fraction(10)**(exponent - digits + 1)
    lo = floor(lower / unit)
    hi = ceil(upper / unit)
    base = 10**(digits - 1)
    mantissas = ", ".join(
        f"{value // base}.{value % base:0{digits - 1}d}" for value in (lo, hi)
    )
    return f"({mantissas})e{exponent:+d}"


def main():
    require(sum(count for _, count, h in ROWS if h == HEAVY) == 153, "heavy count")
    require(sum(count for _, count, h in ROWS if h == 0) == 15, "massless count")
    require(HEAVY == Fraction(1, 4*10**14), "heavy squared mass")
    x_lo, x_hi = atan_bounds(5, 18)
    y_lo, y_hi = atan_bounds(239, 6)
    pi_bounds = 16*x_lo - 4*y_hi, 16*x_hi - 4*y_lo

    spectra = {}
    previous_angle_hi = 0
    for label, ordinal, left, right in ANGLES:
        d_lo, d_hi = Fraction(left), Fraction(right)
        require(d_lo < d_hi and d_lo*d_hi > 0, f"signed angle box for {ordinal}")
        require((d_lo > 0) == label.endswith("+"), f"angle sign for {ordinal}")
        d_lo, d_hi = sorted((abs(d_lo), abs(d_hi)))
        require(previous_angle_hi < d_lo < d_hi and 6*d_hi < Fraction(1, 2),
                f"ordered half-turn boxes for {ordinal}")
        previous_angle_hi = d_hi
        spectra[label] = tuple(charge_bounds(d_lo, d_hi, q, pi_bounds) for q, _, _ in ROWS)
        require(all(0 < lo < hi < 4 for lo, hi in spectra[label]),
                f"positive charged coordinates for {ordinal}")

    print("168 complex components, 16 modes each, 2688 modes total")
    reference = spectra["L+"]
    print("s=0, determinant divided by D(L+)")
    print(f"  L+  {ANGLES[0][1]}: 1 (exact)")
    previous = Fraction(1)
    for label, ordinal, _, _ in ANGLES[1:]:
        bounds = ratio_bounds(reference, spectra[label], 0)
        require(previous < bounds[0], f"disjoint reference ratio for {ordinal}")
        print(f"  {label}  {ordinal}: {scientific(bounds)}")
        previous = bounds[1]

    for near_label, far_label in (("L-", "M+"), ("M-", "O-")):
        near, far = spectra[near_label], spectra[far_label]
        print(f"Closest branches, D({far_label}) / D({near_label})")
        previous = None
        for title, shift in (("0", 0), ("h_heavy", HEAVY), ("1e-8", Fraction("1e-8"))):
            bounds = ratio_bounds(near, far, shift)
            require(previous is None or bounds[1] < previous, "decreasing benchmark ratios")
            print(f"  s={title}: {scientific(bounds)}")
            previous = bounds[0]
        print(f"  limit of s^2 * (R(s)-1): {scientific(leading_coefficient(near, far))}")


if __name__ == "__main__":
    main()
