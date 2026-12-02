#!/usr/bin/env python3
"""Certify the fixed-connection Wilson-angle one-loop matter energy difference."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MASS = "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses"
SOURCES = {
    f"{MASS}.md": "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    f"{MASS}.py": "227d026a2e0e02a5aaa51a8610a805561ce258a398da1b54c03d2612068f4dac",
}
S_LOW = "5.01785655107748777295102e-7"
S_HIGH = "5.01785655107748777295103e-7"
SHORT_END = Fraction(11, 20)
LONG_START = 10_000
EPSTEIN_CUBE = 20


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def positive_bound(name, value, upper):
    assert 0 < value < ball(upper), (name, value)
    print(f"{name} < {upper}")


def interval(name, lower, upper, left, right):
    assert ball(left) < lower and upper < ball(right), (name, lower, upper)
    print(f"{name} in ({left}, {right})")


def crossing_inputs():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    mass = run_path(str(HERE / f"{MASS}.py"))
    for name, digest in mass["SOURCES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    moving = run_path(str(HERE / f"{mass['MOVING']}.py"))
    window = run_path(str(HERE / f"{mass['WINDOW']}.py"))
    _, mu, threshold_start, target = mass["crossing_inputs"](moving)
    mass["check_gram_gaps"]()
    threshold_tail = mass["heat_bounds"](window, threshold_start, target)
    mass["mass_bounds"](moving, mu, target, threshold_tail)
    mass_lower, mass_upper = map(ball, mass["MASS_BRACKET"])
    assert ball(S_LOW) < (mass_lower / mass["KK"])**2
    assert (mass_upper / mass["KK"])**2 < ball(S_HIGH) < ball("5.02e-7")

    sigma = (0, 0, Fraction(1, 2), Fraction(-1, 2))
    direction = (0, 0, 1, -1)
    changed = []
    for name, charge, color, weak in moving["FIELDS"]:
        twist = tuple((spin + Fraction(charge, 2) * axis) % 1
                      for spin, axis in zip(sigma, direction, strict=True))
        if twist == (0, 0, 0, 0):
            changed.append((name, color * weak))
        else:
            assert twist == tuple(spin % 1 for spin in sigma)
    assert changed == [("Q", 6), ("L", 2)]
    return window, sum(degeneracy for _, degeneracy in changed)


def odd_winding_shells(radius):
    """Group by five times the squared winding length in the G0 metric."""
    shells = Counter()
    for a, b, c, d in product(range(-radius, radius + 1), repeat=4):
        if (c - d) % 2:
            numerator = 5 * (a*a + b*b + c*c + d*d) - (a + b + c + d)**2
            shells[numerator] += 1
    assert min(shells) == 4 and shells[4] == 4
    return shells


def flat_energy(pi, fermion_factor):
    # 4(Theta_0 - Theta_half) = 8 sum over odd windings of k_w.
    shells = odd_winding_shells(EPSTEIN_CUBE)
    epstein = sum(multiplicity * (arb(5) / numerator)**4
                  for numerator, multiplicity in shells.items())
    prefactor = fermion_factor * 48 / (pi**6 * arb(5).sqrt())
    finite = prefactor * epstein
    # q_dual(w) >= ||w||_infinity^2/2. At radius j there are at most
    # 80 j^3 points, so the omitted Epstein sum is below 320/N^4.
    omitted = prefactor * 320 / EPSTEIN_CUBE**4
    positive_bound("flat Epstein truncation energy bound", omitted, "4.525e-6")
    return finite, finite + omitted


def ultraviolet_loss(pi, fermion_factor, window):
    # Each winding deficit is between zero and twice its free coefficient.
    # The integral of tau^-5 exp(-A/tau) up to a is exp(-A/a) P(A/a)/A^4.
    def polynomial_ratio(action):
        x = action / ball(SHORT_END)
        return (6 + 6*x + 3*x**2 + x**3) / action**4

    finite = arb(0)
    for numerator, multiplicity in odd_winding_shells(window["CUBE"]).items():
        action = pi**2 * numerator / 5
        finite += multiplicity * (-action / ball(SHORT_END)).exp() * polynomial_ratio(action)
    first_omitted = pi**2 * (window["CUBE"] + 1)**2 / 2
    tail = polynomial_ratio(first_omitted) * window["gaussian_cube_tail"](
        pi**2 / (2 * ball(SHORT_END))
    )
    prefactor = fermion_factor * 16 * pi**2 / arb(5).sqrt()
    positive_bound("short-time winding truncation energy bound", prefactor * tail, "1e-310")
    return prefactor * (finite + tail)


def frame_loss(fermion_factor, theta_upper):
    s_upper = ball(S_HIGH)
    frame_bound = (10 * s_upper).exp() * theta_upper(Fraction(10))
    positive_bound("B^2 upper bound minus one", frame_bound - 1, "5.060e-6")
    grid = [SHORT_END]
    while grid[-1] < 10:
        grid.append(min(Fraction(10), grid[-1] * Fraction(65, 64)))
    grid.append(Fraction(LONG_START))
    total = arb(0)
    for left, right in zip(grid[:-1], grid[1:], strict=True):
        inverse = ball(1 / left - 1 / right)
        inverse_squared = ball(1 / left**2 - 1 / right**2)
        total += theta_upper(left) * ((frame_bound - 1) * inverse_squared / 2
                                      + s_upper * inverse)
    return fermion_factor * 8 * total


def infrared_bounds(fermion_factor, theta_upper):
    time_after_five = LONG_START - 5
    half_trace = ball("4.1") * (-ball("0.12") * time_after_five).exp()
    periodic_trace = 4 * (-ball(S_LOW) * LONG_START).exp()
    periodic_trace += ball("4.1") * (-ball("1.54") * time_after_five).exp()
    integrable_weight = fermion_factor / (2 * LONG_START**2)

    # The flat trace difference is at most 4 Theta_0. Subtracting K_0
    # only decreases the nonnegative deficit, so it can be dropped here.
    loss = integrable_weight * (4 * theta_upper(Fraction(10)) + half_trace)
    actual_tail = integrable_weight * (periodic_trace + half_trace)
    positive_bound("long-time absolute fermion energy bound", actual_tail, "2.02e-9")
    return loss


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    ctx.prec, ctx.threads = 256, 1
    window, degeneracy = crossing_inputs()
    _, momentum = window["lattice_shells"]()

    def theta_upper(time):
        rate = ball(time)
        finite = sum(multiplicity * (-rate * q).exp()
                     for q, multiplicity in momentum.items())
        tail = window["gaussian_cube_tail"](rate)
        assert tail < ball("3.0e-15")  # Uniform for time >= SHORT_END.
        return finite + tail

    pi = arb.pi()
    fermion_factor = 2 * degeneracy / (4 * pi)**2
    assert (fermion_factor * pi**2).contains(1)
    flat_lower, flat_upper = flat_energy(pi, fermion_factor)
    ultraviolet = ultraviolet_loss(pi, fermion_factor, window)
    middle = frame_loss(fermion_factor, theta_upper)
    infrared = infrared_bounds(fermion_factor, theta_upper)
    positive_bound("short-time loss energy bound", ultraviolet, "1.577e-5")
    positive_bound("frame-region loss energy bound", middle, "5.446e-5")
    positive_bound("long-time loss energy bound", infrared, "2.027e-9")
    loss = ultraviolet + middle + infrared
    positive_bound("total loss energy bound", loss, "7.023e-5")
    interval("flat fermion difference / M_KK^4", flat_lower, flat_upper,
             "0.03933577", "0.03934031")
    interval("curved fermion difference / M_KK^4", flat_lower - loss, flat_upper,
             "0.0392655", "0.03934031")
    # A massless periodic complex doublet adds J_flat/(8 pi^2), or
    # 1/32 of the reference with four internal Dirac levels and eight SM entries.
    interval("massless Higgs difference / M_KK^4", flat_lower / 32, flat_upper / 32,
             "0.00122924", "0.00122939")
    print("fixed-connection Wilson competitor certificate passed")


if __name__ == "__main__":
    main()
