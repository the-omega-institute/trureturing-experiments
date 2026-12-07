"""Exact label-jet determinant and spectator kinetic pairing."""

from fractions import Fraction
from itertools import permutations
from math import prod


def determinant(matrix):
    size = len(matrix)
    total = Fraction(0)
    for order in permutations(range(size)):
        parity = sum(order[i] > order[j] for i in range(size) for j in range(i + 1, size))
        total += (-1) ** parity * prod(matrix[i][order[i]] for i in range(size))
    return total


def check_volume_root():
    masses_squared = (Fraction(1, 8), Fraction(1, 10), Fraction(3, 20), Fraction(1, 4))
    temporal_energy = (1 + masses_squared[0]) / 2
    spatial_energy = sum((Fraction(1, 4) + mass) / 4 for mass in masses_squared[1:])
    assert temporal_energy == Fraction(9, 16)
    assert temporal_energy + spatial_energy == Fraction(7, 8)
    trace_coefficient = (Fraction(2, 3) + Fraction(13, 12)) / 2
    assert trace_coefficient == temporal_energy + spatial_energy


def check_label_jet(epsilon):
    conformal_factor = 1 + epsilon**2 / 2
    grad_phi = (epsilon**2 / 5, -epsilon**2 / 3, epsilon**2 / 7)
    scaled = ((2, *(-2 * derivative for derivative in grad_phi)),
              *((0, *(-int(i == j) - grad_phi[j] for j in range(3))) for i in range(3)))
    common = epsilon**2 / conformal_factor**2
    jacobian = tuple(tuple(common * coefficient for coefficient in row) for row in scaled)
    expected = -2 * epsilon**8 * (1 + sum(grad_phi)) / conformal_factor**8
    assert determinant(jacobian) == expected < 0

    # The temporal block is e^phi and the observable coefficient is epsilon e^(-2phi).
    evaluation = epsilon / conformal_factor**2
    paired_equal_time_derivative = -evaluation**2 / conformal_factor
    assert paired_equal_time_derivative == -epsilon**2 / conformal_factor**5 < 0


if __name__ == "__main__":
    check_volume_root()
    for amplitude in (Fraction(1, 8), Fraction(-1, 16), Fraction(1, 64)):
        check_label_jet(amplitude)
    print("Exact volume root, independent label determinant and spectator pairing verified.")
