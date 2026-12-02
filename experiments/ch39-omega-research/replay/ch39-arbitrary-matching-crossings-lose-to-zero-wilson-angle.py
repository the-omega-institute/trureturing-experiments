#!/usr/bin/env python3
"""Arb bounds for the five-tower matching and full Wilson-energy comparison."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
GAUGE = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
VACUUM = "ch39-fixed-crossing-wilson-vacuum-energy-competitor"
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
SOURCES = {
    f"{GAUGE}.md": "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    f"{VACUUM}.md": "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{SPECTRUM}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
}
CHARGES = (1, -4, 2, -3, 6)
MULTIPLICITIES = (6, 3, 3, 2, 1)
LIGHT_GAP = Fraction(1, 3560)
RADIUS = Fraction("0.016776")
PERIODIC_GAP = Fraction("0.00164")
DIAMETER = 12


def ball(value):
    exact = Fraction(value)
    return arb(exact.numerator) / exact.denominator


def require(condition, explanation):
    if not condition:
        raise RuntimeError(explanation)


def heat_theta(momentum, window, time):
    time = ball(time)
    finite = sum(count * (-time * q).exp() for q, count in momentum.items())
    tail = window["gaussian_cube_tail"](time)
    return finite + tail


def check_matching(window, spectrum, momentum, winding):
    fields = spectrum["source_fields"]()
    require(tuple((name, charge) for name, charge, _ in fields) ==
            (*zip(("Q", "U", "D", "L", "E"), CHARGES, strict=True), ("N", 0)),
            "The source fields differ from the five towers and neutral tower")
    require(spectrum["SHORT"] == (0, 0, 1, -1), "Wrong short-line direction")
    positive, j0 = window["verify_sources_and_weights"]()
    require(positive == Fraction(268, 15), "Wrong positive projected weight")
    split = Fraction(15, 4)
    uv, trace, _, _ = window["trace_bounds"](split, winding, momentum)
    projected = window["projected_bound"](positive, uv, trace, split, LIGHT_GAP, jensen=False)
    ceiling = j0 + projected
    require(ceiling < ball("-0.01491"), f"Matching upper bound: {ceiling}")

    spread_factor = window["SM_BETA"][0] - window["SM_BETA"][2]
    require(spread_factor == Fraction("11.1"), "Wrong inverse-coupling spread factor")
    require(spread_factor * Fraction("0.0013") < Fraction("0.01491"),
            "The near-match tolerance does not force a light tower")
    b_squared = (6 * ball(LIGHT_GAP)).exp() * heat_theta(momentum, window, 6)
    require(b_squared < ball("1.001810"), f"Ground-section sup bound: {b_squared}")
    require(LIGHT_GAP / (2 - Fraction("1.001810")) < RADIUS**2, "Arc radius too small")
    transferred = (ball(LIGHT_GAP).sqrt() + arb(2).sqrt() * ball(RADIUS))**2
    require(transferred < ball(PERIODIC_GAP), f"Periodic ground-state bound: {transferred}")
    print("No light Q/L tower implies J < -0.01491; spread <= 0.0013 forces a light tower")
    print("Light tower: phase radius < 0.016776; periodic s < 0.00164")


def check_angular_bound(pi):
    charge_square_sum = sum(m * q**2 for q, m in zip(CHARGES, MULTIPLICITIES, strict=True))
    even_square_sum = sum(m * q**2 for q, m in zip(CHARGES, MULTIPLICITIES, strict=True)
                          if q % 2 == 0)
    odd_square_sum = charge_square_sum - even_square_sum
    require((charge_square_sum, even_square_sum, odd_square_sum) == (120, 96, 24),
            "Wrong charge moments")
    # At the centers the rational cosines and the sine multiples of sqrt(3)/2
    # follow from the indices modulo 2 and modulo 6, respectively.
    half = sum(m * (1 - (-1)**(q % 2))
               for q, m in zip(CHARGES, MULTIPLICITIES, strict=True))
    cos_sixths = (1, Fraction(1, 2), Fraction(-1, 2), -1, Fraction(-1, 2), Fraction(1, 2))
    sin_multipliers = (0, 1, 1, 0, -1, -1)
    satellite = sum(m * (1 - cos_sixths[q % 6])
                    for q, m in zip(CHARGES, MULTIPLICITIES, strict=True))
    satellite_derivative = sum(m * q * sin_multipliers[q % 6]
                               for q, m in zip(CHARGES, MULTIPLICITIES, strict=True))
    require(half == satellite == 16 and satellite_derivative == 0, "Wrong arc-center values")
    max_even_phase = 12 * pi * ball(RADIUS)
    require(max_even_phase < pi and even_square_sum * max_even_phase.cos() > odd_square_sum,
            "The central arc is not certified convex")
    satellite_min = ball(satellite) - 2 * pi**2 * charge_square_sum * ball(RADIUS / 3)**2
    require(satellite_min > ball("15.92"), f"Satellite angular bound: {satellite_min}")
    require(2 * sum(MULTIPLICITIES) == 30, "Wrong angular upper bound")
    print("Three closed candidate arcs: A(d) > 15.92; all angles: 0 <= A <= 30")


def diameter_count(j):
    return 20*j**3 + 10*j


def winding_counts():
    """Count each five-integer class once, with minimum coordinate zero."""
    first, even, odd, diameters = Counter(), Counter(), Counter(), Counter()
    for values in product(range(DIAMETER + 1), repeat=5):
        if min(values) != 0:
            continue
        diameter = max(values)
        if not diameter:
            continue
        diameters[diameter] += 1
        numerator = 5 * sum(v*v for v in values) - sum(values)**2
        k = values[2] - values[3]
        if abs(k) == 1:
            first[numerator] += 1
        if k % 2:
            odd[numerator] += 1
        elif k:
            even[numerator] += 1
    require(diameters == {j: diameter_count(j) for j in range(1, DIAMETER + 1)},
            "The winding enumeration disagrees with the diameter shell formula")
    require(first[4] == odd[4] == 4 and min(even) == 10, "Wrong first winding shells")
    return first, even, odd


def check_flat_and_competitor(pi, first, even):
    scale = 3 / (arb(5).sqrt() * pi**8)

    def finite(counts):
        return scale * sum(count / ball(Fraction(q5, 5))**4 for q5, count in counts.items())

    n = DIAMETER
    even_tail = scale * 16 * ball(Fraction(20, 4*n**4) + Fraction(10, 6*n**6))
    first_sum = finite(first)
    even_sum = finite(even) + even_tail
    require(first_sum > ball("0.00244"), f"First-harmonic lower bound: {first_sum}")
    require(even_sum < ball("0.000104"), f"Even-harmonic upper bound: {even_sum}")
    flat_lower = ball("0.00244") * ball("15.92") - 30 * ball("0.000104")

    # Use all diameter shells and the integral upper bounds for zeta(3), zeta(5).
    quadratic_coefficient = scale * 240 * pi**2 * 16 * (20 * ball("1.5") + 10 * ball("1.25"))
    low_angle_energy = quadratic_coefficient * ball("0.001")**2
    require(low_angle_energy < ball("0.00023"), f"Low-angle competitor bound: {low_angle_energy}")
    print(f"Diameter <= {n}: first harmonic > 0.00244; all nonzero even harmonics < 0.000104")
    print("All fixed connections: |V_F(d)-V_F(0)|/M_KK^4 < 0.00023 for |d|_T <= 0.001")
    return flat_lower


def short_loss(pi, odd, cutoff):
    def integrated_winding(exponent):
        x = exponent / cutoff
        return (-x).exp() * (6 + 6*x + 3*x**2 + x**3) / exponent**4

    finite = sum(count * integrated_winding(pi**2 * q5 / 5) for q5, count in odd.items())
    j = DIAMETER + 1
    rate = pi**2 / (2 * cutoff)
    ratio = ball(Fraction(j+1, j)**3) * (-rate * (2*j+1)).exp()
    require(0 < ratio < 1, f"Short-loss tail ratio: {ratio}")
    tail = diameter_count(j) * integrated_winding(pi**2 * j**2 / 2) / (1 - ratio)
    return 8 * pi**2 * (finite + tail) / arb(5).sqrt()


def long_loss(momentum, window, cutoff):
    epsilon = (ball("5.1") * ball(PERIODIC_GAP)).exp() * heat_theta(momentum, window, "5.1") - 1
    require(epsilon < ball("0.0092"), f"Long-loss frame constant: {epsilon}")
    left = (cutoff, ball("1.5"), arb(2), arb(3), arb(5), arb(10))
    inverse_right = [1/r for r in left[1:]] + [arb(0)]
    total = arb(0)
    for l, inv_r in zip(left, inverse_right, strict=True):
        # All passed times are exact integers or rationals, not floating point.
        inv_l = 1/l
        theta = sum(count * (-l*q).exp() for q, count in momentum.items())
        theta += window["gaussian_cube_tail"](l)
        integral = ball("0.0092") * (inv_l**2 - inv_r**2) / 2
        integral += ball(PERIODIC_GAP) * (inv_l - inv_r)
        total += 4 * theta * integral
    return total


def main():
    ctx.threads, ctx.prec = 1, 256
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"Source changed: {name}")
    window = run_path(str(HERE / f"{WINDOW}.py"))
    spectrum = run_path(str(HERE / f"{SPECTRUM}.py"))
    winding, momentum = window["lattice_shells"]()
    check_matching(window, spectrum, momentum, winding)
    pi = arb.pi()
    check_angular_bound(pi)
    first, even, odd = winding_counts()
    flat_lower = check_flat_and_competitor(pi, first, even)

    cutoff = ball(Fraction(6, 5))
    short = short_loss(pi, odd, cutoff)
    long = long_loss(momentum, window, cutoff)
    require(short < ball("0.02469"), f"Short loss: {short}")
    require(long < ball("0.03679"), f"Long loss: {long}")
    loss = 30 * (ball("0.02469") + ball("0.03679")) / (8*pi**2)
    require(loss < ball("0.02336"), f"Energy loss: {loss}")
    require(flat_lower - loss > ball("0.0123"), f"Energy gap: {flat_lower-loss}")
    require(flat_lower - loss - ball("0.00023") > ball("0.0120"), "Low-band energy gap")
    print("Odd winding losses before 30/(8*pi^2): short < 0.02469; long < 0.03679")
    print("At every match and near-match: (V_F(d)-V_F(0))/M_KK^4 > 0.0123")
    print("Every same-connection angle in the low band lowers that energy by > 0.0120 M_KK^4")


if __name__ == "__main__":
    main()
