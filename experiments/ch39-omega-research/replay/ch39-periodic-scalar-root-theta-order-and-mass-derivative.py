#!/usr/bin/env python3
"""Replay two zeta ordinals, the root theta factorization, and two scalar moments."""

from collections import Counter
from itertools import product
from math import factorial

from flint import acb, arb, ctx

KK = 2 * 10**16
PRIMAL_RADIUS = 5
DUAL_DIAMETER = 8
# Charge, complex scalar multiplicity (including representation dimension), mass in GeV.
FIELDS = (
    (1, 60, 10**9), (-4, 27, 10**9), (2, 27, 10**9), (-3, 30, 10**9),
    (6, 9, 10**9), (1, 12, 0), (-4, 3, 0),
)
# Ordinal, nearest integer, exact dyadic outer bracket, endpoint Hardy signs.
ZEROS = (
    (1665780304, 5336817, ("602267490.9375", "602267490.953125"), (1, -1)),
    (2852211511, 8877903, ("1001884150.15625", "1001884150.1875"), (-1, 1)),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def hardy_sign(height):
    half = arb(1) / 2
    phase = acb(half / 2, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = (acb(0, phase).exp() * acb(half, height).zeta()).real
    require(value < 0 or value > 0, "Hardy Z sign must be strict")
    return 1 if value > 0 else -1


def absolute_angles():
    theta724, theta804 = ((1 - arb(i) / 1734).acos() for i in (724, 804))
    difference_clock = (theta804 - theta724) / (2 * arb.pi())
    result = []
    for ordinal, lift, endpoints, signs in ZEROS:
        left, right = map(arb, endpoints)
        require(left.is_exact() and right.is_exact(), "exact outer endpoints")
        counts = left.zeta_nzeros(), right.zeta_nzeros()
        require(all(count.is_exact() for count in counts), "exact zero counts")
        require(counts == (ordinal - 1, ordinal), f"ordinal {ordinal}")
        require((hardy_sign(left), hardy_sign(right)) == signs, "outer Hardy signs")
        for _ in range(86):
            midpoint = (left + right) / 2
            require(midpoint.is_exact(), "exact bisection midpoint")
            if hardy_sign(midpoint) == signs[0]:
                left = midpoint
            else:
                right = midpoint
        require(right - left <= arb(2)**-91, "isolating bracket width")
        signed = lift - difference_clock * left.union(right)
        angle = abs(signed)
        require(angle < arb(1) / 2, "nearest integer lift")
        print(f"zeta ordinal {ordinal}: N=({ordinal-1}, {ordinal}), d={signed.str(22)}")
        result.append(signed)
    require(result[0] < 0 < result[1], "signed difference clocks")
    d1, d2 = map(abs, result)
    max_charge = max(abs(charge) for charge, _, _ in FIELDS)
    require(0 < d1 < d2 < arb(1) / (4 * max_charge), "ordered small-angle window")
    require(arb(2).sqrt() * max_charge * d2 < arb(1) / 200, "primal relative shift")
    return d1, d2


def squared_norm(vector):
    return sum(component * component for component in vector)


def primal_shells(radius):
    shells = Counter()
    for n in product(range(-radius, radius + 1), repeat=4):
        s = n[2] + n[3]
        r = n[2] - n[3]
        doubled_base = 2 * (n[0]**2 + n[1]**2 + (n[0] + n[1] + s)**2) + s*s
        length = squared_norm(n) + sum(n)**2
        require((s - r) % 2 == 0 and doubled_base + r*r == 2 * length,
                "exact parity and quadratic form")
        shells[length, r] += 1
    return shells


def dual_shells(diameter):
    shells = Counter()
    diameters = Counter()
    for w in product(range(-diameter, diameter + 1), repeat=4):
        spread = max(0, *w) - min(0, *w)
        if not 0 < spread <= diameter:
            continue
        length = 5 * squared_norm(w) - sum(w)**2
        require(2 * length >= 5 * spread**2, "dual diameter length bound")
        shells[length, w[2] - w[3]] += 1
        diameters[spread] += 1
    for j in range(1, diameter + 1):
        require(diameters[j] == 20 * j**3 + 10 * j, f"dual diameter count {j}")
    return shells


def shell_tail(first, decay, coefficient, degree):
    """Bound sum_{j>=first} coefficient * j**degree * exp(-decay * j**2)."""
    j = arb(first)
    ratio = ((j + 1) / j)**degree * (-decay * (2*j + 1)).exp()
    require(ratio < 1, "geometric tail ratio")
    return coefficient * j**degree * (-decay * j*j).exp() / (1 - ratio)


def shifted_q(length, character, shift):
    return length + 2 * shift * character + 2 * shift**2


def check_theta_factorization():
    radius = 8
    first = radius + 1
    primal = primal_shells(radius)
    base_shells = Counter()
    for n1, n2, s in product(range(-radius, radius + 1), repeat=3):
        doubled_base = 2 * (n1*n1 + n2*n2 + (n1 + n2 + s)**2) + s*s
        base_shells[doubled_base, s % 2] += 1

    def one_dimensional(a, x):
        partial = sum((-a * (j + x)**2).exp() for j in range(-radius, radius + 1))
        # For |x| <= 1/2, (j+x)^2 >= (|j|-1/2)^2.
        tail = 2 * (-a * (first - arb(1)/2)**2).exp() / (1 - (-2*a*first).exp())
        return partial + arb(0, tail)

    require((1 - arb(2).sqrt() / (4 * first))**2 > arb("0.9"), "test-box shift")
    angles = (arb(0), arb(1)/8, arb(1)/4)
    for z in (arb(1)/2, arb(2)):
        even, odd = (
            sum(count * (-z * length / 2).exp()
                for (length, p), count in base_shells.items() if p == parity)
            + arb(0, shell_tail(first, z/2, 26, 2))
            for parity in (0, 1)
        )
        require(even > odd > 0, "positive parity contrast at sample")
        direct_values = []
        for x in angles:
            direct = sum(count * (-z * shifted_q(length, r, x)).exp()
                         for (length, r), count in primal.items())
            direct += arb(0, shell_tail(first, arb("0.9")*z, 80, 3))
            split = (even - odd) * one_dimensional(2*z, x)
            split += odd * one_dimensional(z/2, 2*x)
            require(direct.overlaps(split), f"theta decomposition at z={z}, x={x}")
            direct_values.append(direct)
        require(direct_values[0] > direct_values[1] > direct_values[2], "sample ordering")
    print("Theta split: exact quadratic identity and six interval comparisons passed.")


def primal_integral(power, rate, split):
    """Integral of exp(-rate*u) / u**power from split to infinity."""
    boundary = (-split * rate).exp()
    moment_two = boundary / split + rate * (-split * rate).ei()
    if power == 2:
        return moment_two
    return (boundary / split**2 - rate * moment_two) / 2


def dual_integral(power, length, split):
    """Integral of exp(-length/u) / u**(power+2) from zero to split."""
    lower = length / split
    polynomial = sum(lower**j / factorial(j) for j in range(power + 1))
    return factorial(power) * (-lower).exp() * polynomial / length**(power + 1)


def integrated_tail_bounds(power, split, prefactor):
    first = PRIMAL_RADIUS + 1
    primal = shell_tail(first, arb("0.99")*split, 160, 3)
    primal /= (power - 1) * split**(power - 1)
    # After u = split/y, the incomplete-gamma prefactor decreases with diameter.
    first = DUAL_DIAMETER + 1
    decay = arb.pi()**2 / (2 * split)
    lower = decay * first**2
    gamma_factor = sum(
        arb(factorial(power)) / (factorial(power - j) * lower**(j + 1))
        for j in range(power + 1)
    )
    dual = 2 * prefactor * gamma_factor * shell_tail(first, decay, 30, 3)
    dual /= split**(power + 1)
    return primal, dual


def heat_moments(d1, d2):
    pi = arb.pi()
    prefactor = pi*pi / arb(5).sqrt()
    primal, dual = primal_shells(PRIMAL_RADIUS), dual_shells(DUAL_DIAMETER)
    moments = {}
    bounds = ((2, "2.601e-45", "2.750e-54"), (3, "4.139e-46", "8.822e-55"))
    for power, direct_cap, winding_cap in bounds:
        direct_tail, winding_tail = integrated_tail_bounds(power, pi, prefactor)
        require(direct_tail < arb(direct_cap) and winding_tail < arb(winding_cap),
                "integrated truncation bounds")
        dual_weights = {
            length: prefactor * dual_integral(power, pi*pi * length / 5, pi)
            for length in {length for length, _ in dual}
        }
        total = arb(0)
        for charge, multiplicity, mass in FIELDS:
            x, y = charge*d1, charge*d2
            mass_squared = (arb(mass) / KK)**2
            direct = sum(
                count * (primal_integral(power, shifted_q(length, r, x) + mass_squared, pi)
                         - primal_integral(power, shifted_q(length, r, y) + mass_squared, pi))
                for (length, r), count in primal.items()
            )
            phases = {r: (2*pi*r*x).cos() - (2*pi*r*y).cos() for _, r in dual}
            # The omitted positive mass factor lies in this interval at every 0<u<=pi.
            mass_factor = (-pi * mass_squared).exp().union(arb(1))
            winding = sum(
                count * dual_weights[length] * phases[r] * mass_factor
                for (length, r), count in dual.items()
            )
            row = direct + winding + arb(0, direct_tail + winding_tail)
            require(row > 0, f"positive scalar moment p={power}, q={charge}, m={mass}")
            total += multiplicity * row
        moments[power] = total
        print(f"p={power}: primal tail < {direct_cap}, "
              f"winding tail < {winding_cap} per complex component")
    return moments


def main():
    ctx.prec = 160
    d1, d2 = absolute_angles()
    check_theta_factorization()
    m = heat_moments(d1, d2)
    pi = arb.pi()
    delta_v = KK**4 * m[3] / (16*pi*pi)
    delta_h = -KK**2 * m[2] / (6*pi)
    mass_derivative = -KK**2 * m[2] / (16*pi*pi)
    require(mass_derivative.overlaps(3 * delta_h / (8*pi)), "mass-derivative normalization")
    require(arb("1.0159715924e49") < delta_v < arb("1.0159715925e49"),
            "vacuum difference enclosure")
    require(arb("-9.907278951e18") < delta_h < arb("-9.907278950e18"),
            "curvature difference enclosure")
    require(arb("-1.182594314e18") < mass_derivative < arb("-1.182594313e18"),
            "mass derivative enclosure")
    print(f"Delta V(0) [GeV^4] = {delta_v.str(12)}")
    print(f"Delta H(0) [GeV^2] = {delta_h.str(12)}")
    print(f"d Delta V / dh (0) [GeV^2] = {mass_derivative.str(12)}")


if __name__ == "__main__":
    main()
