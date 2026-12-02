#!/usr/bin/env python3
"""Certify the full fixed-connection Wilson Hessian at the half-turn crossing."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
ENERGY = "ch39-fixed-crossing-wilson-vacuum-energy-competitor"
MOVING = "ch39-trivial-flat-boundary-physical-gauge-intersection"
SOURCES = {
    f"{ENERGY}.md": "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    f"{ENERGY}.py": "cb0bbc60712f61389b0b8f211ad877a6c36c71bac1f217d9f2fa10929cf67b44",
}
DIAMETER = 12
SHORT_END = Fraction(4, 5)
LONG_START = 10_000
DIRECTIONS = ("short line", "three-cycle standard space", "block contrast")


def winding_shells(diameter):
    """Use sorted five-tuples modulo common translation, with minimum zero."""
    counts = Counter()
    # Five times the unit-direction second moments, by winding parity.
    moments = Counter()
    for rest in combinations_with_replacement(range(diameter + 1), 4):
        if rest[-1] == 0:
            continue
        values = (0, *rest)
        total = sum(values)
        squared = sum(value**2 for value in values)
        numerator = 5 * squared - total**2
        repeated = prod(factorial(count) for count in Counter(values).values())
        counts[numerator] += 120 // repeated

        for a, b in combinations(values, 2):
            parity = (a - b) % 2
            remaining_sum = total - a - b
            remaining_squared = squared - a*a - b*b
            weights = (
                30 * (a - b)**2,
                10 * (3 * remaining_squared - remaining_sum**2),
                2 * (2 * total - 5 * (a + b))**2,
            )
            for direction, weight in enumerate(weights):
                moments[numerator, parity, direction] += Fraction(weight, repeated)

    assert counts[4] == 10 and min(counts) == 4
    assert sum(counts.values()) == (diameter + 1)**5 - diameter**5 - 1
    for numerator, count in counts.items():
        for direction in range(3):
            unshifted = moments[numerator, 0, direction] + moments[numerator, 1, direction]
            assert unshifted == Fraction(numerator * count, 4)
    return counts, moments


def reference_sums(moments, weights, ball):
    sums = [arb(0) for _ in DIRECTIONS]
    for (numerator, parity, direction), weight in moments.items():
        radial = (arb(5) / numerator)**4
        sums[direction] += radial * ball(weight * weights[parity] / 5)
    return sums


def ultraviolet_error(counts, pi, weight_bound, ball, positive_bound):
    rate = pi**2 / ball(SHORT_END)

    def polynomial_over_q_cubed(q):
        # P(rate*q)/q^3, decreasing in q.
        return rate**3 + 3 * rate**2 / q + 6 * rate / q**2 + 6 / q**3

    finite = arb(0)
    for numerator, count in counts.items():
        q = arb(numerator) / 5
        finite += count * (-rate * q).exp() * polynomial_over_q_cubed(q)
    first = DIAMETER + 1
    first_q = arb(first**2) / 2
    ratio = ball(Fraction(first + 1, first)**3) * (-rate * (2 * first + 1) / 2).exp()
    assert 0 < ratio < 1
    tail = 30 * first**3 * (-rate * first_q).exp() / (1 - ratio)
    scale = arb(weight_bound) / 12
    tail *= scale * polynomial_over_q_cubed(first_q)
    positive_bound("short-time winding tail", tail, "1e-440")
    return scale * finite + tail


def frame_error(pi, error_scale, s_upper, frame_excess, theta_upper, ball):
    # Cauchy-Schwarz in winding space leaves tau^-2 times the square root
    # of Theta_0(tau) Theta_0(2 tau) (frame_excess + s_upper * tau).
    moment_constant = 512 * arb(-2).exp() / pi**4
    total = arb(0)
    left = SHORT_END
    while left < LONG_START:
        right = min(Fraction(LONG_START), left * Fraction(65, 64))
        moment = moment_constant * theta_upper(left) * theta_upper(2 * left)
        moment *= frame_excess + s_upper * ball(right)
        total += moment.sqrt() * ball(1 / left - 1 / right)
        left = right
    return error_scale * total


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    energy = run_path(str(HERE / f"{ENERGY}.py"))
    window, _ = energy["crossing_inputs"]()
    ball, positive_bound, interval = (
        energy["ball"], energy["positive_bound"], energy["interval"]
    )
    fields = run_path(str(HERE / f"{MOVING}.py"))["FIELDS"]
    odd_charge = sum(color * weak * charge**2 for _, charge, color, weak in fields if charge % 2)
    even_charge = sum(color * weak * charge**2 for _, charge, color, weak in fields if charge % 2 == 0)
    assert (odd_charge, even_charge) == (24, 96)
    fermion_weights = (-odd_charge - even_charge, -odd_charge + even_charge)
    higgs_weights = (Fraction(9, 4), Fraction(-9, 4))
    weight_bound = max(map(abs, fermion_weights))
    print(f"charge-squared multiplicities: {odd_charge}, {even_charge}")

    counts, moments = winding_shells(DIAMETER)
    fermion = reference_sums(moments, fermion_weights, ball)
    higgs = reference_sums(moments, higgs_weights, ball)
    # The unweighted S5-invariant radial tail is isotropic in dimension four.
    radial_tail = ball(Fraction(80, DIAMETER**2) + Fraction(20, DIAMETER**4)) / 4
    flat_error = weight_bound * radial_tail
    higgs_error = ball(Fraction(9, 4)) * radial_tail
    positive_bound("flat fermion Hessian tail", flat_error, "16.70")
    positive_bound("Higgs Hessian tail", higgs_error, "0.314")

    _, momentum = window["lattice_shells"]()

    # All requested times are at least 4/5. Above 10 use monotonicity.
    def theta_upper(time):
        rate = ball(min(time, Fraction(10)))
        finite = sum(count * (-rate * q).exp() for q, count in momentum.items())
        tail = window["gaussian_cube_tail"](rate)
        assert tail < ball("5.2e-24")
        return finite + tail

    pi = arb.pi()
    prefactor = 12 / (arb(5).sqrt() * pi**6)
    interval("Hessian prefactor in cycle units", prefactor, prefactor, "0.00558", "0.00559")
    error_scale = weight_bound / (2 * prefactor)
    s_upper = ball(energy["S_HIGH"])
    frame_excess = (10 * s_upper).exp() * theta_upper(Fraction(10)) - 1
    positive_bound("Fourier frame excess", frame_excess, "5.060e-6")
    short = ultraviolet_error(counts, pi, weight_bound, ball, positive_bound)
    middle = frame_error(pi, error_scale, s_upper, frame_excess, theta_upper, ball)
    long = error_scale * 4 * theta_upper(Fraction(10)) / (pi**2 * LONG_START)
    positive_bound("short-time Hessian error", short, "13.50")
    positive_bound("frame-region Hessian error", middle, "49.62")
    positive_bound("long-time Hessian error", long, "0.436")
    error = short + middle + long
    positive_bound("curved versus flat Hessian error", error, "64")

    flat_limits = ((447, 482), (-653, -619), (-364, -330))
    curved_limits = ((383, 546), (-717, -555), (-428, -266))
    higgs_limits = ((-18, -16), (8, 10), (1, 3))
    for name, value, scalar, flat, curved, scalar_bounds in zip(
        DIRECTIONS, fermion, higgs, flat_limits, curved_limits, higgs_limits, strict=True
    ):
        interval("flat fermion " + name, value - flat_error, value + flat_error, *flat)
        total_error = flat_error + error
        interval("curved fermion " + name, value - total_error, value + total_error, *curved)
        interval("Higgs " + name, scalar - higgs_error, scalar + higgs_error, *scalar_bounds)

    total_error = flat_error + error
    lower = 2 * (fermion[0] - total_error)
    upper = 2 * (fermion[0] + total_error)
    interval("curved fermion d curvature", lower, upper, 767, 1091)
    interval("curved fermion d curvature / M_KK^4", prefactor * lower, prefactor * upper,
             "4.28", "6.10")
    assert all(fermion[i] + total_error < 0 for i in (1, 2))
    assert lower > 0
    combined_error = total_error + higgs_error
    assert fermion[0] + higgs[0] - combined_error > 0
    assert all(fermion[i] + higgs[i] + combined_error < 0 for i in (1, 2))
    print("Fermion Hessian inertia (negative, zero, positive): (3, 0, 1)")
    print("Fermion plus massless Higgs inertia (negative, zero, positive): (3, 0, 1)")


if __name__ == "__main__":
    main()
