#!/usr/bin/env python3
"""Enclose the relative one-loop Newton and vacuum terms of two scalar KK spectra."""

from collections import Counter
from itertools import product
from math import factorial

from flint import acb, arb, ctx

KK = 2 * 10**16
D_MAX = "9.35e-8"
# Ordinal, nearest difference-clock integer, dyadic cuts, signs, signed angle bounds.
ZEROS = (
    (1665780304, 5336817, ("602267490.9375", "602267490.953125"), (1, -1),
     ("-9.33795355399e-8", "-9.33795355397e-8")),
    (2852211511, 8877903, ("1001884150.15625", "1001884150.1875"), (-1, 1),
     ("9.34152325953e-8", "9.34152325955e-8")),
)
# q = 6Y, weak dimension, color dimension, number of fields, bare mass in GeV.
FIELDS = (
    (1, 2, 3, 10, 10**9),
    (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
DIRECT_RADIUS = 5
WINDING_DIAMETER = 8


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def hardy_sign(height, pi):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * pi.log() / 2
    value = (acb(0, theta).exp() * acb(arb(1) / 2, height).zeta()).real
    require(value > 0 or value < 0, f"undecided Hardy sign at {height}")
    return 1 if value > 0 else -1


def zero_angles(pi):
    theta_724, theta_804 = ((1 - arb(s) / 1734).acos() for s in (724, 804))
    frequency = (theta_804 - theta_724) / (2 * pi)
    angles = []
    for ordinal, lift, cuts, signs, bounds in ZEROS:
        left, right = map(arb, cuts)
        require(left.is_exact() and right.is_exact(), f"dyadic cuts for {ordinal}")
        counts = (left.zeta_nzeros(), right.zeta_nzeros())
        require(all(count.is_exact() for count in counts)
                and counts == (ordinal - 1, ordinal), f"total zero counts for {ordinal}")
        require((hardy_sign(left, pi), hardy_sign(right, pi)) == signs,
                f"Hardy sign change for {ordinal}")
        for _ in range(86):
            midpoint = (left + right) / 2
            require(midpoint.is_exact(), f"dyadic midpoint for {ordinal}")
            if hardy_sign(midpoint, pi) == signs[0]:
                left = midpoint
            else:
                right = midpoint
        angle = lift - frequency * left.union(right)
        lower, upper = map(arb, bounds)
        require(lower < angle < upper and abs(angle) < arb(D_MAX) < arb(1) / 2,
                f"nearest-integer angle enclosure for {ordinal}")
        angles.append(angle)
        print(f"n={ordinal}: N=({ordinal - 1}, {ordinal}), signs={signs}, d={angle.str(27)}",
              flush=True)
    require(0 < -angles[0] < angles[1], "angle magnitude ordering")
    return angles


def lattice_bins():
    direct, winding = Counter(), Counter()
    direct_shells, winding_shells = Counter(), Counter()
    for vector in product(range(-DIRECT_RADIUS, DIRECT_RADIUS + 1), repeat=4):
        length = sum(v * v for v in vector) + sum(vector)**2
        direct[length, vector[2] - vector[3]] += 1
        direct_shells[max(map(abs, vector))] += 1
    for vector in product(range(-WINDING_DIAMETER, WINDING_DIAMETER + 1), repeat=4):
        diameter = max(0, *vector) - min(0, *vector)
        if 0 < diameter <= WINDING_DIAMETER:
            length = 5 * sum(v * v for v in vector) - sum(vector)**2
            winding[length, abs(vector[2] - vector[3])] += 1
            winding_shells[diameter] += 1
            require(2 * length >= 5 * diameter**2, "dual diameter bound")
    require(direct_shells[0] == 1
            and all(direct_shells[j] == 64 * j**3 + 16 * j
                    for j in range(1, DIRECT_RADIUS + 1)), "direct shell counts")
    require(all(winding_shells[j] == 20 * j**3 + 10 * j
                for j in range(1, WINDING_DIAMETER + 1)), "winding shell counts")
    return direct, winding


def gaussian_shell_tail(start, rate):
    """Bound the sum of j^3 exp(-rate j^2) from start to infinity."""
    j = arb(start)
    ratio = ((j + 1) / j)**3 * (-rate * (2 * j + 1)).exp()
    require(0 < ratio < 1, "geometric majorant ratio")
    return j**3 * (-rate * j**2).exp() / (1 - ratio)


def direct_moments(lower, energy):
    """Integrals from lower to infinity of z^-p exp(-energy*z), for p=2,3."""
    argument = -lower * energy
    boundary = argument.exp() / lower
    second = boundary + energy * argument.ei()
    third = (boundary / lower - energy * second) / 2
    return second, third


def winding_moments(pi, length):
    """Massless integrals from zero to pi of z^(-p-2) exp(-c/z), p=0,...,3."""
    c = pi**2 * length / 5
    x = c / pi
    return tuple((-x).exp() * sum(factorial(p) // factorial(k) * x**k
                                 for k in range(p + 1)) / c**(p + 1)
                 for p in range(4))


def report_interval(label, value, lower, upper):
    require(arb(lower) < value < arb(upper), f"{label}: {value.str(35)}")
    print(f"{label} in ({lower}, {upper}); Arb {value.str(31)}", flush=True)


def main():
    ctx.prec, ctx.threads = 192, 1
    pi = arb.pi()
    first, second = zero_angles(pi)
    direct, winding = lattice_bins()
    weights = [weak * color * copies for _, weak, color, copies, _ in FIELDS]
    require(sum(weights) == 168, "complex field count")
    require(1 - max(abs(q) for q, *_ in FIELDS) * arb(D_MAX) > arb("0.99").sqrt(),
            "shifted direct-lattice lower bound")

    # z=(M_KK/mu)^2 for the finite matching-scale comparison only.
    mu = 1000 * arb("26.90320645").exp()
    require(482963273787050 < mu < 482963273787051, "fixed matching scale")
    cutoff = (KK / mu)**2
    require(cutoff > pi, "matching-scale lower proper time")
    direct_tail = (160 / pi
                   * gaussian_shell_tail(DIRECT_RADIUS + 1, arb("0.99") * pi))
    first_winding = WINDING_DIAMETER + 1
    require(pi * first_winding**2 / 2 > 4, "dual integral majorant at first omitted shell")
    poisson = pi**2 / arb(5).sqrt()
    dual_tail = 60 * poisson * gaussian_shell_tail(first_winding, pi / 2)
    require(direct_tail < arb("1e-44") and dual_tail < arb("1e-49"), "tail bounds")
    print(f"per-component integral tail bounds: direct {direct_tail.str(9)}, "
          f"dual {dual_tail.str(9)}", flush=True)

    moments = {length: winding_moments(pi, length) for length in {n for n, _ in winding}}
    full_second = arb(0)
    full_third = arb(0)
    cutoff_second = arb(0)
    for (q, _, _, _, mass), weight in zip(FIELDS, weights, strict=True):
        a, b = q * first, q * second
        beta_squared = (arb(mass) / KK)**2
        high_second, high_third, finite_second = arb(0), arb(0), arb(0)
        for (length, harmonic), copies in direct.items():
            energy_a = length + 2 * harmonic * a + 2 * a**2 + beta_squared
            energy_b = length + 2 * harmonic * b + 2 * b**2 + beta_squared
            require(energy_a > 0 and energy_b > 0, "strictly positive KK mass squared")
            a_second, a_third = direct_moments(pi, energy_a)
            b_second, b_third = direct_moments(pi, energy_b)
            high_second += copies * (b_second - a_second)
            high_third += copies * (b_third - a_third)
            finite_second += copies * (direct_moments(cutoff, energy_b)[0]
                                       - direct_moments(cutoff, energy_a)[0])
        phases = {h: (2 * pi * h * b).cos() - (2 * pi * h * a).cos()
                  for h in {harmonic for _, harmonic in winding}}
        low_second, low_third = arb(0), arb(0)
        for (length, harmonic), copies in winding.items():
            if harmonic == 0:
                continue  # This whole character cancels at the two holonomies.
            phase = copies * phases[harmonic]
            l0, l1, l2, l3 = moments[length]
            # For t>=0, 0 <= exp(-t) - (1-t) <= t^2/2.
            remainder = beta_squared**2 / 2
            low_second += phase * (l2 - beta_squared * l1 + arb(0).union(remainder * l0))
            low_third += phase * (l3 - beta_squared * l2 + arb(0).union(remainder * l1))
        full_second += weight * (high_second + poisson * low_second)
        full_third += weight * (high_third + poisson * low_third)
        cutoff_second += weight * finite_second

    full_error = arb(0, sum(weights) * (direct_tail + dual_tail).upper())
    cutoff_error = arb(0, sum(weights) * direct_tail.upper())
    newton_factor = KK**2 / (6 * pi)
    vacuum_factor = -KK**4 / (16 * pi**2)
    report_interval("Delta H, full (GeV^2)", newton_factor * (full_second + full_error),
                    "-9.907278950874e18", "-9.907278950872e18")
    report_interval("Delta V, full (GeV^4)", vacuum_factor * (full_third + full_error),
                    "1.0159715924356e49", "1.0159715924360e49")
    report_interval("Delta H, matching-scale cutoff (GeV^2)",
                    newton_factor * (cutoff_second + cutoff_error),
                    "-7.473369119846e18", "-7.473369119845e18")


if __name__ == "__main__":
    main()
