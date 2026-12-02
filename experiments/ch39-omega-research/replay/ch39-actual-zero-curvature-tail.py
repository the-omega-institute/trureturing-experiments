#!/usr/bin/env python3
"""Exact replay of the ball, clock-box and action algebra."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def norm_squared(vector):
    return sum(x * x for x in vector) - Fraction(sum(vector) ** 2, 5)


def verify_balls():
    lattice = tuple(product(range(-2, 3), repeat=4))
    step = tuple(Fraction(-k, 5) for k in (4, 3, 2, 1))
    points = ((0, 0, 0, 0), step, tuple(-x for x in step))
    shortest = min(norm_squared(shift) for shift in lattice if any(shift))
    require(shortest == Fraction(4, 5), "shortest lattice vector")
    require(Fraction(9, 5) > shortest, "outside-box bound for short lattice vectors")
    distances = []
    for p, q in combinations(points, 2):
        reduced = tuple((x - y + Fraction(1, 2)) % 1 - Fraction(1, 2)
                        for x, y in zip(p, q, strict=True))
        require(all(abs(x) <= Fraction(2, 5) for x in reduced), "fifth-torsion box")
        distances.append(min(norm_squared(tuple(x + n for x, n in zip(reduced, shift, strict=True)))
                             for shift in lattice))
    require(Fraction(1, 5) * (3 - Fraction(2, 5)) ** 2 > Fraction(2, 5),
            "outside-box bound for reduced bubble displacements")
    require(distances == [Fraction(2, 5)] * 3, "three pairwise squared distances")
    radius = Fraction(1, 4)
    require((2 * radius) ** 2 < shortest and (2 * radius) ** 2 < min(distances),
            "disjoint Euclidean balls")
    ball_volume_over_pi_squared = Fraction(1, 2)
    bubble_mass_over_pi_squared = 8
    limit = len(points) * bubble_mass_over_pi_squared**2 / ball_volume_over_pi_squared
    bound = limit / 4
    require(limit == 384 and bound == 96, "three-ball limit and half-mass bound")
    print(f"shortest lattice norm squared={shortest}; bubble distances squared={distances}")
    print(f"r<L/4; liminf coefficient >= {limit}; half-mass coefficient > {bound}, units pi^2/r^4")
    for exponent in (3, 4, 5):
        print(f"r/L=2^-{exponent}: L^4 J>{bound * 9 * 2**(4 * exponent)} via pi>3")


def verify_frequencies():
    denominator = 867
    radicands = tuple(denominator ** 2 - a * a for a in (745, 505, 465))
    require(radicands == (196664, 496664, 535464), "frequency radicands")
    require(all(isqrt(n) ** 2 != n for n in (*radicands, *(a*b for a, b in combinations(radicands, 2)))),
            "nontrivial distinct quadratic characters")
    require(all((2*a) % denominator for a in (745, 505, 465)), "nonintegral double real parts")
    print(f"frequency radicands={radicands}; distinct nontrivial characters")


def verify_boxes():
    # Integer endpoints in units of 10^-19. The input endpoints are from 32a07d22.
    unit = 10**19
    half = unit // 2
    inner, outer = 933250000000, 934900000000
    require((Fraction(inner, unit), Fraction(outer, unit))
            == (Fraction("93.325e-9"), Fraction("93.49e-9")), "54f3906d difference band")
    arcs = ((-outer, -inner), (inner, outer))
    zeros = (
        (1665780304, (9721373689985451000, 9721373689985451100),
         (-933795355399, -933795355397)),
        (2852211511, (6608224412286515200, 6608224412286515300),
         (934152325953, 934152325955)),
    )
    margin = unit // 50
    for (ordinal, (u_lo, u_hi), (d_lo, d_hi)), (arc_lo, arc_hi) in zip(zeros, arcs, strict=True):
        require(half + margin < u_lo < u_hi < unit - margin, "reference first-clock wall margin")
        require(arc_lo < d_lo < d_hi < arc_hi, "strict signed angle box")
        print(f"ordinal {ordinal}: u={u_lo, u_hi}, d={d_lo, d_hi} in units 10^-19")
    band = Fraction(sum(hi - lo for lo, hi in arcs), unit)
    require(band == Fraction("3.30e-10"), "two arc length")
    require(band * (1 - 4 * Fraction(margin, unit)) == Fraction("3.036e-10"), "old compact area")
    for exponent in (5, 8, 16):
        grid = 2 ** (exponent + 1)
        eta = Fraction(1, 2 ** exponent)
        center = grid // 2
        closed = ((center - 2, center - 1), (center + 1, center + 2))
        compact = ((1, center - 1), (center + 1, grid - 1))
        require(all(clo <= lo < hi <= chi for (lo, hi), (clo, chi) in zip(closed, compact, strict=True)),
                "closed near-wall intervals lie inside stable compact phase set")
        require(half + unit * Fraction(1, grid) < zeros[0][1][0] < zeros[0][1][1]
                < unit * (1 - Fraction(1, grid)), "reference in the same upper component")
        punctured = ((center - 2, center), (center, center + 2))
        punctured_width = Fraction(sum(hi - lo for lo, hi in punctured), grid)
        closed_width = Fraction(sum(hi - lo for lo, hi in closed), grid)
        upper_width = Fraction(closed[1][1] - closed[1][0], grid)
        require(punctured_width == 2 * eta and closed_width == eta, "near-wall clock widths")
        require(upper_width * band / 2 == Fraction("8.25e-11") * eta,
                "one component and one reflection area")
        print(f"eta=2^-{exponent}: punctured area={2 * eta * band}, closed area={eta * band}, "
              f"same-component same-sign area={eta * band / 4}")


def verify_action():
    # Exact algebra for the common stabilizer, both signs of the gap and the lower bound.
    count = 0
    for delta, delta_j, epsilon, margin, w in product(
        (-17, 0, 23), (2, 5), (Fraction(1, 7), 3), (Fraction(1, 11), 1), (0, 1, 4)
    ):
        delta_k = 31
        gap = delta + epsilon * delta_k
        amplitude = Fraction(abs(gap), delta_j) + margin
        for sign in (-1, 1):
            coefficient = sign * amplitude
            require(sign * (gap + coefficient * delta_j) >= margin * delta_j > 0,
                    "energy reversal")
            polynomial = coefficient * w**2 + epsilon * w**3
            square = epsilon * w * (w + coefficient / (2 * epsilon))**2
            require(polynomial + coefficient**2 * w / (4 * epsilon) == square >= 0,
                    "boundedness identity")
            count += 1
    print(f"{count} exact sign and square-completion comparisons")


if __name__ == "__main__":
    verify_balls()
    verify_frequencies()
    verify_boxes()
    verify_action()
