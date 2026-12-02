#!/usr/bin/env python3
"""Replay the full-matter angle-energy comparison through zeta height 10**8."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, isqrt


HEIGHT_LIMIT = 10**8
PREFIX_COUNT = 248_008_025
CENSUS_RADIUS = Fraction("5.78e-8")
CURVATURE_RADIUS = Fraction("93.49e-9")
WINNER_CAP = Fraction("1.874e-9")
COMPETITOR_FLOOR = Fraction("5.408e-9")

# q = 6Y, color times weak dimension, massless and massive copies.
FIELDS = (
    (1, 6, 2, 10),
    (-4, 3, 1, 9),
    (2, 3, 0, 9),
    (-3, 2, 0, 15),
    (6, 1, 0, 9),
)
MASS_RATIO = Fraction(10**9, 2 * 10**16)
DIAMETER = 12
DRIFT_DIAMETER = 10**6

# 7fe79f9f closed-window census, in strict order of |d|.
# Entries are (ordinal, nearest turn, left numerator); right numerator is j+3.
PREFIX_CUTS = (
    (138053051, 511300, 272484994476216823188820224579),
    (72129444, 278400, 148366560653588811494805945041),
    (41548776, 166307, 88629301733528653217067165556),
    (245969563, 879275, 468588389434926936304473667634),
    (134200379, 497910, 265349117151669413551663973188),
    (223088767, 802207, 427516858916069503337524450122),
    (44044639, 175610, 93587111050213428305232253977),
    (170699532, 623947, 332517494325167817760254786558),
    (204102383, 737915, 393253989241009220398931150945),
    (247266845, 883632, 470910347426206723446999809547),
    (148014940, 545823, 290883194093444619253450392763),
    (48552071, 192329, 102497098577410426664795101283),
    (63157891, 245889, 131040607875508863075640379228),
    (103501720, 390343, 208023880694003882825647345510),
    (113388366, 425168, 226583023922313978934308342119),
    (147167906, 542893, 289321721310760228253952384111),
    (7372546, 33363, 17780005614500808422225747870),
)
SIGNED_BOXES = {
    138053051: ("-1.8733403566e-9", "-1.8733403563e-9"),
    72129444: ("-5.408307328e-9", "-5.408307327e-9"),
    41548776: ("1.0366777570e-8", "1.0366777571e-8"),
    1665780304: ("-9.33795355399e-8", "-9.33795355397e-8"),
    2852211511: ("9.34152325953e-8", "9.34152325955e-8"),
}
# Outer count cuts and proposed inner dyadic cuts from the two-zero replays.
MATCH_CUTS = (
    (1665780304, 5336817, "602267490.9375", "602267490.953125",
     "602267490.94450792419074513"),
    (2852211511, 8877903, "1001884150.15625", "1001884150.1875",
     "1001884150.17014259946751592"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def arctan_bounds(denominator):
    terms = 12
    partial = sum(
        Fraction((-1)**j, (2*j + 1) * denominator**(2*j + 1))
        for j in range(terms)
    )
    return partial, partial + Fraction(1, (2*terms + 1) * denominator**(2*terms + 1))


def pi_bounds():
    low_5, high_5 = arctan_bounds(5)
    low_239, high_239 = arctan_bounds(239)
    return 16*low_5 - 4*high_239, 16*high_5 - 4*low_239


def sqrt_bounds(value):
    scale = 10**20
    square = value * scale**2
    root = isqrt(square.numerator // square.denominator)
    return Fraction(root, scale), Fraction(root + 1, scale)


def winding_moment():
    diameters = Counter()
    lengths = Counter()
    short_line_squares = Counter()
    for w in product(range(-DIAMETER, DIAMETER + 1), repeat=4):
        diameter = max(*w, 0) - min(*w, 0)
        if 0 < diameter <= DIAMETER:
            length = 5 * sum(x*x for x in w) - sum(w)**2
            lengths[length] += 1
            short_line_squares[length] += (w[2] - w[3])**2
            diameters[diameter] += 1
    require(diameters == {j: 20*j**3 + 10*j for j in range(1, DIAMETER + 1)},
            "diameter shell counts")
    require(sum(lengths.values()) == 122_460 and len(lengths) == 215,
            "diameter-12 representatives and length bins")
    require(min(lengths) == 4 and max(lengths) == 864, "extreme truncated lengths")
    require(all(10*short_line_squares[length] == length*count
                for length, count in lengths.items()), "permutation average in every bin")
    moment = sum(Fraction(125*count, 2*length**3) for length, count in lengths.items())
    return lengths, moment


def moment_tail(diameter):
    return Fraction(40, diameter**2) + Fraction(10, diameter**4)


def rational_comparison():
    pi_low, pi_high = pi_bounds()
    sqrt_five_low, sqrt_five_high = sqrt_bounds(Fraction(5))
    k_low = 3 / (2*sqrt_five_high*pi_high**6)
    k_high = 3 / (2*sqrt_five_low*pi_low**6)

    family = sum(dim*q*q for q, dim, _, _ in FIELDS)
    light = sum(dim*n0*q*q for q, dim, n0, _ in FIELDS)
    heavy = sum(dim*n1*q*q for q, dim, _, n1 in FIELDS)
    fermion = 8 * family
    total = light + heavy + fermion
    fourth = sum(dim*(8+n0+n1)*q**4 for q, dim, n0, n1 in FIELDS)
    require((light, heavy, fermion, total, fourth) == (60, 1194, 960, 2214, 40518),
            "charge moments")
    require(sum(dim*(n0+n1) for _, dim, n0, n1 in FIELDS) == 168,
            "complex scalar multiplicity")

    lengths, moment = winding_moment()
    tail = moment_tail(DIAMETER)
    require(Fraction("21.65824063642") < moment < Fraction("21.65824063643"),
            "finite winding moment")
    mass_loss = MASS_RATIO**2 * pi_high**2 * Fraction(max(lengths), 5) / 3
    require(mass_loss < Fraction("2e-12"), "relative mass loss throughout the box")
    zero_lower = (light + heavy*(1 - Fraction("2e-12")) - fermion)*moment - fermion*tail
    require(zero_lower > 0, "positive zero-angle curvature bracket")
    upper = k_high * total * (moment + tail)

    # exp(7/3) > 10 implies log(10**6) < 14.
    require(sum(Fraction(7, 3)**j / factorial(j) for j in range(7)) > 10,
            "log bound for the curvature drift")
    zeta3_upper = sum(Fraction(1, j**3) for j in range(1, 129)) + Fraction(1, 2*128**2)
    drift = (
        6*CURVATURE_RADIUS**2 * fourth*8 * (20*15 + 10*zeta3_upper)
        / (sqrt_five_low*pi_low**4)
        + 2*k_high*total*moment_tail(DRIFT_DIAMETER)
    )
    require(drift < Fraction("2.5e-8"), "uniform curvature drift")
    lower = k_low * zero_lower - Fraction("2.5e-8")
    ell, h = Fraction("4.25661"), Fraction("33.88854")
    require(ell < lower and upper < h, "uniform lower and upper curvature")

    # Reproduce the all-torus bound from the nine massive families.
    mass_sum = Fraction()
    for length, count in lengths.items():
        q_star = Fraction(length, 5)
        sqrt_q_low, _ = sqrt_bounds(q_star)
        mass_sum += count / (q_star**2 * sqrt_q_low)
    _, sqrt_two_high = sqrt_bounds(Fraction(2))
    mass_sum += 4*sqrt_two_high * (Fraction(20, DIAMETER) + Fraction(10, 3*DIAMETER**3))
    require(mass_sum < 302, "all-torus mass-correction sum")
    sqrt_pi_low, _ = sqrt_bounds(pi_low)
    leading = 36 / (sqrt_five_high*pi_high**8 * Fraction(4, 5)**4)
    loss = 9*family * 75 * MASS_RATIO * 302 / (64*sqrt_five_low*pi_low**4*sqrt_pi_low)
    torus_coefficient = Fraction("0.0040929")
    require(leading - loss > torus_coefficient, "global torus lower bound")
    far_coefficient = 2*torus_coefficient

    require(0 < WINNER_CAP < COMPETITOR_FLOOR < CENSUS_RADIUS < CURVATURE_RADIUS,
            "ordering of comparison radii")
    winner_upper = h*WINNER_CAP**2/2
    near_ratio = ell*COMPETITOR_FLOOR**2/(2*winner_upper)
    far_ratio = far_coefficient*CURVATURE_RADIUS**2/winner_upper
    require(near_ratio > Fraction("1.04603"), "separation on the closed inner band")
    require(far_ratio > Fraction("1.20234"), "separation on the closed outer band")
    require(ell*Fraction("93.37e-9")**2/(2*winner_upper) > 310,
            "separation from the two matching zeros")
    require(winner_upper < Fraction("5.951e-17"), "winner energy upper bound")

    print("J=12: 122460 oriented representatives, 215 length bins, max q_*=864/5")
    print("S_J in (21.65824063642, 21.65824063643); mass loss < 2e-12")
    print("Charge moments: scalar (60, 1194), Dirac absolute bound 960")
    print("For all allowed A: |F_A''| < 33.88854 globally, "
          "F_A'' > 4.25661 for |d| <= 93.49e-9 turns")
    print("F_A(d) > 0.0081858*d^2 for 0 < |d| <= 1/2 turns")
    print("Winner energy < 5.951e-17; competitor ratios > 1.04603 and > 1.20234")


def verify_angles():
    from flint import acb, arb, ctx

    ctx.prec, ctx.threads = 192, 1

    def ball(value):
        value = Fraction(value)
        return arb(value.numerator)/value.denominator

    def count(height):
        require(height.is_exact(), "exact count endpoint")
        value = height.zeta_nzeros()
        require(value.is_exact(), "exact total count")
        return int(value.unique_fmpz())

    def hardy_sign(height):
        require(height.is_exact(), "exact Hardy endpoint")
        theta = acb(arb(1)/4, height/2).lgamma().imag-height*arb.pi().log()/2
        value = (acb(0, theta).exp()*acb(arb(1)/2, height).zeta()).real
        require(value > 0 or value < 0, "strict Hardy sign")
        return 1 if value > 0 else -1

    def check_count(ordinal, left, right):
        require(0 < left < right and (count(left), count(right)) == (ordinal-1, ordinal),
                f"height count for {ordinal}")

    theta244, theta724, theta804 = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    first = (theta724-theta244)/(2*arb.pi())
    difference = (theta804-theta724)/(2*arb.pi())

    def clock(ordinal, turns, left, right):
        height = left.union(right)
        phase = first*height
        lift = phase.floor().unique_fmpz()
        require(lift is not None, f"first clock lift at {ordinal}")
        u = phase-int(lift)
        require(0 < u < 1 and not u.contains(arb(1)/2), f"stable first clock at {ordinal}")
        d = turns-difference*height
        require(0 < abs(d) < arb(1)/2, f"signed representative at {ordinal}")
        if ordinal in SIGNED_BOXES:
            low, high = map(ball, SIGNED_BOXES[ordinal])
            require(low < d < high, f"signed closed angle enclosure at {ordinal}")
            print(f"{ordinal}: u={u.str(23)}, d={d.str(21)} turns")
        return abs(d)

    guard = arb(2)**-72
    require(count(arb(0)) == 0, "empty positive prefix at height zero")
    require(all(count(arb(HEIGHT_LIMIT) + j*guard) == PREFIX_COUNT for j in (-1, 0, 1)),
            "full count and cutoff guards")
    radius = ball(CENSUS_RADIUS)
    require((-1+radius)/difference < 0 < radius/difference, "first closed window")
    require((886120+radius)/difference < HEIGHT_LIMIT < (886121-radius)/difference,
            "last closed window and height cutoff")
    distances = []
    for ordinal, turns, numerator in PREFIX_CUTS:
        left, right = numerator*guard, (numerator+3)*guard
        check_count(ordinal, left, right)
        require(right < HEIGHT_LIMIT, f"prefix height at {ordinal}")
        require(hardy_sign(left) != hardy_sign(right), f"Hardy sign change at {ordinal}")
        distance = clock(ordinal, turns, left, right)
        require(distance < radius, f"closed-window membership at {ordinal}")
        distances.append(distance)
    require(all(a < b for a, b in zip(distances, distances[1:])), "strict angle ordering")
    require(distances[0] < ball(WINNER_CAP) and distances[1] > ball(COMPETITOR_FLOOR),
            "nearest and next-nearest separation")
    print(f"Height <= {HEIGHT_LIMIT}: {PREFIX_COUNT} zeros counted with multiplicity")
    print("All 17 census cuts, Hardy sign changes, stable first clocks and angle order verified")
    print("Exhaustiveness of the 17 cuts uses the closed-window replay at 7fe79f9f")

    for ordinal, turns, low, high, proposal in MATCH_CUTS:
        outer_left, outer_right = ball(low), ball(high)
        check_count(ordinal, outer_left, outer_right)
        require(outer_left > HEIGHT_LIMIT, f"comparison zero outside the prefix at {ordinal}")
        denominator = 2**60
        numerator = int(Fraction(proposal)*denominator)
        left = ball(Fraction(numerator-32, denominator))
        right = ball(Fraction(numerator+33, denominator))
        require(outer_left < left < right < outer_right, f"nested cuts at {ordinal}")
        left_sign = hardy_sign(left)
        require(left_sign != hardy_sign(right), f"inner Hardy sign change at {ordinal}")
        for _ in range(40):
            mid = (left+right)/2
            if hardy_sign(mid) == left_sign:
                left = mid
            else:
                right = mid
        distance = clock(ordinal, turns, left, right)
        require(ball("93.37e-9") < distance < ball(CURVATURE_RADIUS),
                f"comparison angle on the inner band at {ordinal}")
    print("Both out-of-prefix matching zeros have relative angle energy > 310 times the winner's")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rational-only", action="store_true",
                        help="check winding and comparison constants with the Python standard library")
    args = parser.parse_args()
    rational_comparison()
    if not args.rational_only:
        verify_angles()


if __name__ == "__main__":
    main()
