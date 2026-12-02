#!/usr/bin/env python3
"""Certify two Regge readout collisions for two actual zeta zeros."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations

from flint import acb, arb, ctx, fmpz_mat, fmpz_poly


MASS_UNIT = 10**9
KK_SCALE = 2 * 10**16
# q = 6Y, weak dimension, color dimension, copies, body mass in GeV.
FIELDS = (
    (1, 2, 3, 10, MASS_UNIT),
    (-4, 1, 3, 9, MASS_UNIT),
    (2, 1, 3, 9, MASS_UNIT),
    (-3, 2, 1, 15, MASS_UNIT),
    (6, 1, 1, 9, MASS_UNIT),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
COMPONENTS = sum(weak * color * copies for _, weak, color, copies, _ in FIELDS)

# Ordinal, nearest integer, dyadic height cuts, Hardy Z signs, sign of d.
ZERO_CUTS = (
    (1665780304, 5336817, "602267490.9375", "602267490.953125", (1, -1), -1),
    (2852211511, 8877903, "1001884150.15625", "1001884150.1875", (-1, 1), 1),
)

SCALE_LOW = Fraction("0.999")
SCALE_HIGH = Fraction("0.9995")
PROBES = (
    ("0.08", -1),
    ("0.0843", -1),
    ("0.0860", 1),
    ("0.09", 1),
    ("0.25", 1),
    ("0.2582", 1),
    ("0.2618", -1),
    ("0.30", -1),
)

PATHS_24 = (
    ((0, 1, 2, 4, 6), (0, 1, 2, 5, 7)),
    ((0, 1, 2, 4, 7), (0, 1, 2, 5, 7)),
)
PATHS_28 = (
    ((0, 1, 2, 4, 6), (0, 1, 2, 4, 7), (0, 1, 2, 7, 9)),
    ((0, 1, 2, 4, 7), (0, 1, 2, 4, 8), (0, 1, 2, 7, 8)),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    return arb(value.numerator) / value.denominator


def hardy_sign(height):
    phase = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = (acb(0, phase).exp() * acb(arb(1) / 2, height).zeta()).real
    require(value > 0 or value < 0, f"Hardy Z sign at {height}")
    return 1 if value > 0 else -1


def zero_angles():
    theta_724, theta_804 = ((1 - arb(i) / 1734).acos() for i in (724, 804))
    frequency = (theta_804 - theta_724) / (2 * arb.pi())
    angles = []
    for ordinal, nearest, low, high, signs, difference_sign in ZERO_CUTS:
        lo, hi = arb(low), arb(high)
        require(lo.is_exact() and hi.is_exact(), "exact dyadic cuts")
        for cut, expected in ((lo, ordinal - 1), (hi, ordinal)):
            count = cut.zeta_nzeros()
            require(count.is_exact() and count == expected, f"critical-strip count at {cut}")
        require((hardy_sign(lo), hardy_sign(hi)) == signs, f"Hardy Z signs at {ordinal}")
        for _ in range(86):
            mid = (lo + hi) / 2
            require(mid.is_exact(), "exact Hardy bisection point")
            if hardy_sign(mid) == signs[0]:
                lo = mid
            else:
                hi = mid
        height = lo.union(hi)
        d = nearest - frequency * height
        require(0 < difference_sign * d < arb("9.35e-8"), f"signed difference clock at {ordinal}")
        angles.append(d)
        print(f"n={ordinal}, N=({ordinal - 1},{ordinal}), Hardy signs={signs}, k={nearest}")
        print(f"  height={height.str(31)}, d={d.str(23)}")
    return tuple(angles)


def subdivide(cells, facet, vertex):
    require(facet in cells and all(vertex not in cell for cell in cells), "legal 1-to-5 move")
    return (cells - {facet}) | {(facet - {item}) | {vertex} for item in facet}


def mother_sphere():
    cells = {frozenset(cell) for cell in combinations(range(6), 5)}
    cells = subdivide(cells, frozenset(range(5)), 6)
    face = frozenset(range(4))
    incident = {cell for cell in cells if face <= cell}
    nodes = frozenset.union(*incident)
    opposite = nodes - face
    require(len(incident) == len(opposite) == 2 and not any(opposite <= cell for cell in cells),
            "legal 2-to-4 move")
    cells = (cells - incident) | {nodes - {vertex} for vertex in face}
    first = min(cells, key=lambda cell: tuple(sorted(cell)))
    return subdivide(cells, first, 7)


def cell_polynomial(cells, count, hinge_orders):
    require(len(cells) == count, f"{count}-cell sphere")
    hinges = Counter(hinge for cell in cells for hinge in combinations(sorted(cell), 3))
    require(Counter(hinges.values()) == hinge_orders, f"{count}-cell hinge orders")
    facets = Counter(face for cell in cells for face in combinations(sorted(cell), 4))
    require(set(facets.values()) == {2}, "closed four-manifold facets")
    cells = sorted(cells, key=lambda cell: tuple(sorted(cell)))
    adjacency = [[int(len(left & right) == 4) for right in cells] for left in cells]
    require(all(sum(row) == 5 for row in adjacency), "five dual neighbors")
    minus_laplacian = [[item - 5 * (i == j) for j, item in enumerate(row)]
                       for i, row in enumerate(adjacency)]
    return fmpz_mat(minus_laplacian).charpoly()


def evaluate(poly, x):
    value = arb(0)
    for coefficient in reversed(poly.coeffs()):
        value = value * x + int(coefficient)
    return value


@dataclass(frozen=True)
class Shape:
    p: fmpz_poly
    r: fmpz_poly
    difference: fmpz_poly
    tail_coefficient: int

    def mode(self, x):
        return (evaluate(self.difference, x) / evaluate(self.r, x)).log1p()

    def principal(self, s, spectrum):
        return sum(copies * self.mode(s * energy) for copies, energy in spectrum)

    def tail_bound(self, s):
        # Sum over nonzero momenta, counting all complex components.
        lattice_factor = arb("0.999999")**12 * (KK_SCALE // MASS_UNIT)**12
        return COMPONENTS * self.tail_coefficient * 90 / (lattice_factor * s**6)


def build_shape(mother, paths, count, hinge_orders, reduced_degree, coefficient):
    polynomials = []
    for path in paths:
        cells = mother
        for vertex, facet in enumerate(path, 8):
            cells = subdivide(cells, frozenset(facet), vertex)
        polynomials.append(cell_polynomial(cells, count, hinge_orders))
    left, right = polynomials
    common = left.gcd(right)
    p, r = left // common, right // common
    require(common * p == left and common * r == right, "exact determinant reduction")
    difference = p - r
    require(p.degree() == r.degree() == reduced_degree
            and p.leading_coefficient() == r.leading_coefficient() == 1,
            f"{count}-cell reduced determinants")
    require(difference.degree() == reduced_degree - 6
            and difference.leading_coefficient() == coefficient, f"{count}-cell leading difference")
    require(all(c > 0 for poly in (p, r, difference) for c in poly.coeffs()),
            f"{count}-cell positive polynomial coefficients")
    x = fmpz_poly([0, 1])
    require(all(c >= 0 for c in (coefficient * r - x**6 * difference).coeffs()),
            f"{count}-cell coefficientwise mode bound")
    print(f"{count}-cell pair: hinge orders={hinge_orders}, degree={reduced_degree}, C={coefficient}")
    return Shape(p, r, difference, coefficient)


def principal_spectrum(d):
    return tuple(
        (copies * weak * color,
         (mass // MASS_UNIT)**2 + 2 * (q * (KK_SCALE // MASS_UNIT) * d)**2)
        for q, weak, color, copies, mass in FIELDS
    )


def positive_tail(shape, s):
    return arb(0).union(shape.tail_bound(s).upper())


def verify_scale_ratio(shape, first, second, force):
    """Prove both scale inequalities uniformly over all probes and root windows."""
    min_s, max_s = ball(Fraction(PROBES[0][0])), ball(Fraction(PROBES[-1][0]))
    low, high = ball(SCALE_LOW), ball(SCALE_HIGH)
    min_separation = arb(1) / 1000
    for (_, e1), (_, e2) in zip(first, second, strict=True):
        require(e1 - low * e2 > min_separation and high * e2 - e1 > min_separation,
                "principal arguments strictly ordered at both trial scales")
    # One component of the q=1 light row supplies a uniform readout difference.
    _, e1 = first[5]
    _, e2 = second[5]
    require(max_s * e1 < 3 and max_s * high * e2 < 3, "light arguments in [0,3]")
    derivative_floor = int(force[0]) / (evaluate(shape.p, arb(3)) * evaluate(shape.r, arb(3)))
    difference_floor = min_s * min_separation * derivative_floor
    require(difference_floor > arb("3.39e-19") > shape.tail_bound(low * min_s),
            "uniform gap dominates tail")
    print(f"uniform scale ratio: {float(SCALE_LOW):g} < s2/s1 < {float(SCALE_HIGH):g}")
    print(f"  principal gap > {difference_floor.lower().str(12)}")


def matched_gap(shape, spectra, s, t):
    first, second = spectra
    return (shape.principal(t, second) - shape.principal(s, first)
            + positive_tail(shape, t) - positive_tail(shape, s))


def check_probe(shapes, spectra, s, sign):
    small, large = shapes
    first, second = spectra
    s_ball = ball(Fraction(s))
    lo, hi = SCALE_LOW * Fraction(s), SCALE_HIGH * Fraction(s)
    require(matched_gap(large, spectra, s_ball, ball(lo)) > 0, f"lower s2 bracket at {s}")
    require(matched_gap(large, spectra, s_ball, ball(hi)) < 0, f"upper s2 bracket at {s}")
    for _ in range(60):
        mid = (lo + hi) / 2
        gap = matched_gap(large, spectra, s_ball, ball(mid))
        if gap > 0:
            lo = mid
        elif gap < 0:
            hi = mid
        else:
            break
    t_ball = ball(lo).union(ball(hi))
    delta = (small.principal(t_ball, second) - small.principal(s_ball, first)
             + positive_tail(small, ball(lo)) - positive_tail(small, s_ball))
    require(sign * delta > arb("1e-12"), f"strict full-tower 24-cell sign and margin at {s}")
    print(f"s1={s}  s2={t_ball.str(20)}  Delta24={delta.str(14)}")


def main():
    ctx.prec, ctx.threads = 192, 1
    require(COMPONENTS == 168, "complex scalar multiplicity")
    angles = zero_angles()
    require(max(abs(q) for q, *_ in FIELDS) * max(d.abs_upper() for d in angles)
            < arb("0.000001"), "uniform coordinate displacement for both angles")
    spectra = tuple(principal_spectrum(d) for d in angles)
    mother = mother_sphere()
    small = build_shape(mother, PATHS_24, 24, {3: 33, 4: 21, 5: 3, 6: 7}, 22, 42)
    large = build_shape(mother, PATHS_28, 28, {3: 37, 4: 24, 5: 9, 7: 4}, 23, 36)
    force = large.p * large.r.derivative() - large.p.derivative() * large.r
    require(force.degree() == 39 and all(c > 0 for c in force.coeffs()),
            "28-cell mode decreases strictly")
    verify_scale_ratio(large, *spectra, force)
    min_scale = ball(SCALE_LOW * Fraction(PROBES[0][0]))
    require(max(shape.tail_bound(min_scale).upper() for shape in (small, large))
            < arb("6e-76"), "uniform full nonprincipal tail cap over probe and root scales")
    print("nonprincipal tail < 6e-76 per shape and candidate on all probe and root scales")
    for s, sign in PROBES:
        check_probe((small, large), spectra, s, sign)

    print("At least two disjoint collision windows: s1 in (0.0843,0.0860) and (0.2582,0.2618).")


if __name__ == "__main__":
    main()
