"""Directed finite replay of the rank-two magnetic photon bound."""

from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt

from flint import arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def length_squared(x, y):
    return (4*x*x + 2*x*y + 4*y*y) / 3


def phase_space(x):
    require(0 <= x and x < ball(Fraction(1, 4)), "open two-body threshold")
    return (1 + 2*x) * (1 - 4*x).sqrt()


def check_box_and_charges():
    # The unbounded claim follows from K <= r*r+2*r <= 3*r*r in the proof.
    for k, charges in ((1, (1,)), (-1, (-3, 1, 2)), (10**50+19, (-7, 2, 2))):
        degrees = tuple(abs(k*q) for q in charges)
        K = max(degrees)
        r = isqrt(K)
        require(r*r <= K <= r*r + 2*r <= 3*r*r, "integer square-window bound")
        # Numerator after multiplying both sides of 2 d K/3 >= 2 d²/3 by 3.
        require(all(d*K >= d*d for d in degrees), "species-wise use of max degree")
        vertex_moment = sum((q*d)**2 for q, d in zip(charges, degrees, strict=True))
        require(vertex_moment == k*k*sum(q**4 for q in charges), "charge moment")

    # K=3 can attain the weakest count K/3, even with no edge ties.
    # Enclose sqrt(3)/2 by [6/7, 7/8], enough to determine the integers.
    require(Fraction(6, 7)**2 < Fraction(3, 4) < Fraction(7, 8)**2, "box radius")
    for shift, count in ((Fraction(0), 1), (Fraction(1, 2), 2), (Fraction(1, 17), 1)):
        lower = ceil(-Fraction(6, 7) - shift)
        upper = floor(Fraction(6, 7) - shift)
        require(lower == ceil(-Fraction(7, 8) - shift)
                and upper == floor(Fraction(7, 8) - shift), "integer box endpoints")
        require(upper - lower + 1 == count, "one-dimensional count at K=3")


def check_example(pi, magnetic_frequency):
    copies = 10_000
    degree = 16
    g4_squared = Fraction(8, copies)
    R = ball(copies*g4_squared*degree**2)/(60*arb(5).sqrt()*pi**2)
    B = 2*arb(copies*degree**4)/(320*arb(5).sqrt()*pi**4)
    g8_squared_M0_fourth = (2*pi)**4*ball(g4_squared)/arb(5).sqrt()
    E0_over_M0_fourth = 6*pi**2*degree**2/(arb(5).sqrt()*g8_squared_M0_fourth)
    require((B/E0_over_M0_fourth - R).contains(0), "independent Maxwell normalization")
    require(ball("1.54665679") < R < ball("1.54665680"), "example radial ratio")
    s_over_M0_squared = degree*magnetic_frequency
    threshold = s_over_M0_squared/4
    require(ball("1.10265") < threshold < ball("1.10266"), "pair threshold")
    require(2*s_over_M0_squared > threshold, "first excited Landau level is closed")
    require(ball(Fraction(7, 6)**2) > threshold, "all points outside [-1,1]^2 are closed")

    expected = [Fraction(2, 9), Fraction(5, 9), Fraction(8, 9)]
    for sign in (-1, 1):
        a = (Fraction(1, 2) + sign*Fraction(1, 6),
             Fraction(1, 2) + sign*Fraction(1, 3))
        modes = [length_squared(n+a[0], m+a[1]) for n, m in product(range(-1, 2), repeat=2)]
        open_modes = sorted(h for h in modes if ball(h) < threshold)
        require(all(ball(h) < threshold or ball(h) > threshold for h in modes),
                "each finite lattice point has a strict threshold verdict")
        require(open_modes == expected, "three open modes with unit lattice multiplicity")
        absorption = (ball(copies*g4_squared)*2*degree/(12*pi)
                      * sum(phase_space(ball(h)/s_over_M0_squared) for h in open_modes))
        require(ball("16.86261697") < absorption < ball("16.86261699"),
                "example absorption interval")
        print(f"twist {sign:+d}, a={tuple(map(str, a))}, h={list(map(str, open_modes))}, "
              f"|Im Pi_1|={absorption.str(16)}")
    print(f"K={degree}, N={copies}, R={R.str(16)}, s/M0²={s_over_M0_squared.str(16)}")


def main():
    ctx.prec = 192
    pi = arb.pi()
    magnetic_frequency = arb(3).sqrt()/(2*pi)
    heat_coefficient = -pi*ball(Fraction(3, 5)).sqrt()*magnetic_frequency**3/45
    require((heat_coefficient + 1/(40*arb(5).sqrt()*pi**2)).contains(0),
            "single-chirality heat coefficient normalization")
    check_box_and_charges()
    x_max = Fraction(5, 3)*Fraction(1, 2)/4
    require(x_max == Fraction(5, 24), "mass bound from max eigenvalue")
    weight = 17/(12*arb(6).sqrt())
    require((phase_space(ball(x_max))-weight).contains(0), "phase-space endpoint")
    # 2 Dirac copies, K/3 lattice points, vector cut 1/(12 pi).
    lower_coefficient = 2*weight/(3*12*pi)
    require((lower_coefficient-17/(216*pi*arb(6).sqrt())).contains(0),
            "coefficient in g4² k² sum q^4")
    ratio_multiplier = lower_coefficient*60*arb(5).sqrt()*pi**2
    require(ball("13.54271285") < ratio_multiplier < ball("13.54271286"),
            "ratio multiplier is strictly larger than 13")
    print(f"coefficient of R={ratio_multiplier.str(16)}")
    check_example(pi, magnetic_frequency)


if __name__ == "__main__":
    main()
