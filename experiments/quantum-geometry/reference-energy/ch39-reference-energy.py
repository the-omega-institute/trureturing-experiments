"""Replay the relativistic reference phase estimates on an LRS time slab."""

from decimal import Decimal, localcontext
from itertools import product

D = Decimal
ZERO = (0, 0, 0)
K = (1, 0, 0)
T_EARLY = D(1) / 16
T_LATE = D(1) / 8
G_MAX = D(9) / 8


def add(p, k):
    return tuple(a + b for a, b in zip(p, k))


def dot(p, k):
    return sum(a * b for a, b in zip(p, k))


def norm(k):
    return D(dot(k, k)).sqrt()


def geometry(t):
    s = 1 + t
    return s, s, s**-4


def energy(t, mass, p):
    return (mass**2 + sum(weight * component**2
                          for weight, component in zip(geometry(t), p))).sqrt()


def integrate(function, start, end, panels=64):
    """Composite Simpson replay over a smooth compact interval."""
    step = (end - start) / panels
    odds = sum(function(start + step * j) for j in range(1, panels, 2))
    evens = sum(function(start + step * j) for j in range(2, panels, 2))
    return (function(start) + 4 * odds + 2 * evens + function(end)) * step / 3


def check_transfer_bounds(mass, p, k, ell):
    def transfer(t):
        return energy(t, mass, add(p, k)) - energy(t, mass, p)

    def rectangle(t):
        shifted_p = add(p, ell)
        shifted = energy(t, mass, add(shifted_p, k)) - energy(t, mass, shifted_p)
        return shifted - transfer(t)

    def tangent(t):
        numerator = sum(weight * a * b
                        for weight, a, b in zip(geometry(t), p, k))
        return numerator / energy(t, mass, p)

    duration = T_LATE - T_EARLY
    phase_defect = integrate(rectangle, T_EARLY, T_LATE)
    scalar_defect = integrate(lambda t: transfer(t) - tangent(t), T_EARLY, T_LATE)
    assert abs(phase_defect) <= duration * G_MAX * norm(k) * norm(ell) / mass
    assert abs(scalar_defect) <= duration * G_MAX * norm(k)**2 / (2 * mass)


def check_energy_tail(mass, momenta):
    delta = D(1) / 4
    gap = (1 + delta**2).sqrt() - 1  # G(0) is the identity at the energy slice.
    bra = [D(j + 1) / 13 for j in range(len(momenta))]
    ket = [D((-1)**j) / (j + 3) for j in range(len(momenta))]
    weights = [energy(D(0), mass, p) - mass for p in momenta]
    high = [j for j, p in enumerate(momenta) if norm(p) > mass * delta]
    assert high and len(high) < len(momenta)
    assert all(weights[j] >= mass * gap for j in high)

    tail = abs(sum(bra[j] * ket[j] for j in high))
    bra_energy = sum(weight * a**2 for weight, a in zip(weights, bra))
    ket_energy = sum(weight * a**2 for weight, a in zip(weights, ket))
    assert tail <= (bra_energy * ket_energy).sqrt() / (mass * gap)


def check_zero_momentum_witness(mass):
    # The AB and BA paths are 0 -> ±k -> 0 in either assignment.
    u_difference = integrate(
        lambda t: energy(t, mass, K) - mass, T_EARLY, T_LATE
    )
    first_order = D(35) / 1024  # (1/2) integral from 1/16 to 1/8 of (1+t).
    correction = (T_LATE - T_EARLY) * G_MAX**2 / (8 * mass**2)
    assert 0 < u_difference
    assert 0 <= first_order - mass * u_difference <= correction

    # 2M sin(u) is the modulus of M times the common AB-BA phase factor.
    sine = sum((-1)**j * u_difference**(2 * j + 1) / denominator
               for j, denominator in enumerate((1, 6, 120, 5040)))
    phase_limit = 2 * first_order
    tolerance = 2 * correction + mass * u_difference**3 / 3
    assert 0 < 2 * mass * sine
    assert abs(2 * mass * sine - phase_limit) <= tolerance
    assert energy(D(0), mass, ZERO) - mass == 0
    return 2 * mass * sine


def main():
    transfers = ((1, 0, 0), (0, -2, 1), (1, 2, -2), (-2, 1, 3))
    count = 0
    with localcontext() as context:
        context.prec = 52
        for value in (4, 16, 64, 256, 1024):
            mass = D(value)
            momenta = (ZERO, K, (3, -2, 1), (value, -2 * value, 3),
                       (3 * value, value, 0), (-4 * value, 3, -9 * value))
            for p, k, ell in product(momenta, transfers, transfers):
                check_transfer_bounds(mass, p, k, ell)
                count += 1
            check_energy_tail(mass, momenta)
            phase = check_zero_momentum_witness(mass)
            print(f"M={value:4d}  zero-momentum scaled phase={phase:.12f}")
    print(f"Passed {count} signed-transfer checks and five energy-tail checks.")
    print("The exact limiting zero-momentum phase coefficient is 35/512.")


if __name__ == "__main__":
    main()
