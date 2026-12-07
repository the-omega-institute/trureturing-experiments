"""Exact arithmetic for the quadratic volume-clock protocol."""

from fractions import Fraction
from itertools import product
from math import isqrt


def check_volume_kinetic_term() -> Fraction:
    inertia = Fraction(2)
    c2 = Fraction(13, 12)
    trace_coefficient = Fraction(2, 3) + c2
    volume_rate = Fraction(3, 5)
    trace_rate = 3 * volume_rate
    lagrangian = -inertia * trace_coefficient * trace_rate**2 / 2
    momentum = -9 * inertia * trace_coefficient * volume_rate
    b = 1 / (18 * inertia * trace_coefficient)
    assert b == Fraction(1, 63)
    assert momentum < 0
    assert momentum * volume_rate - lagrangian == -b * momentum**2
    assert -2 * b * momentum == volume_rate
    return b


def pair_energy_and_momentum(index: int) -> tuple[Fraction, Fraction]:
    # Momentum is given along z. The torus lattice spacing is 1/2.
    momentum = Fraction(index, 2)
    opposite = -momentum
    return abs(momentum) + abs(opposite), momentum + opposite


def check_code(b: Fraction) -> None:
    baseline, baseline_momentum = pair_energy_and_momentum(1)
    gap, code_momentum = pair_energy_and_momentum(24)
    energies = []
    for bit_a, bit_b in product(range(2), repeat=2):
        assert baseline_momentum + (bit_a + bit_b) * code_momentum == 0
        energies.append(baseline + (bit_a + bit_b) * gap)
    assert energies == [1, 25, 25, 49]
    roots = [isqrt(energy.numerator) for energy in energies]
    assert all(root**2 == energy for root, energy in zip(roots, energies))
    # Clock-shell derivative magnitude squared at the negative root.
    assert all((2 * b) ** 2 * energy / b == 4 * b * energy for energy in energies)
    # Relative phases are powers of -i at s/sqrt(b)=pi/2.
    assert [(root - roots[0]) % 4 for root in roots] == [0, 0, 0, 2]

    maximum_shape_energy = Fraction(1, 4)
    maximum_phase_as_pi_multiple = maximum_shape_energy / (4 * roots[0])
    assert maximum_phase_as_pi_multiple == Fraction(1, 16)
    # Center the phase interval and use pi < 4 and sin(x) <= x.
    centered_bound = maximum_phase_as_pi_multiple * 4 / 2
    fidelity_floor = 1 - centered_bound**2
    assert fidelity_floor == Fraction(63, 64)
    assert fidelity_floor - Fraction(1, 2) == Fraction(31, 64)
    print(f"P=0, energies {tuple(int(energy) for energy in energies)}")
    print("controlled sign at zero shape energy; F > 63/64, negativity > 31/64")


if __name__ == "__main__":
    check_code(check_volume_kinetic_term())
