"""Check the derivative shear and tilted characteristic identity over Q."""

from fractions import Fraction
from itertools import permutations
from math import prod


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(dot(row, column) for column in transpose(right)) for row in left)


def determinant(matrix):
    """Use the Leibniz formula for the fixed four-dimensional fixture."""
    size = len(matrix)
    value = 0
    for order in permutations(range(size)):
        inversions = sum(
            order[i] > order[j] for i in range(size) for j in range(i + 1, size)
        )
        value += (-1) ** inversions * prod(matrix[i][order[i]] for i in range(size))
    return value


def spatial_form(metric, left, right):
    return dot(left, tuple(dot(row, right) for row in metric))


def check_transverse_shear():
    k = (Fraction(3, 5), Fraction(4, 5))
    transverse = (-k[1], k[0])
    metric = ((Fraction(1, 4), 0), (0, Fraction(9, 16)))
    stiffness = spatial_form(metric, k, k)
    coupling = spatial_form(metric, k, transverse)
    assert 0 < stiffness < 1 and coupling != 0

    # Variables are W_0, W_parallel, W_transverse and U.
    prolonged = ((0, -stiffness, -coupling, 0), (-1, 0, 0, 0),
                 (0, 0, 0, 0), (0, 0, 0, 0))
    diagonal_blocks = ((0, -stiffness, 0, 0), (-1, 0, 0, 0),
                       (0, 0, 0, 0), (0, 0, 0, 0))
    shear = ((1, 0, 0, 0), (0, 1, coupling / stiffness, 0),
             (0, 0, 1, 0), (0, 0, 0, 1))
    energy = ((1, 0, 0, 0), (0, stiffness, 0, 0),
              (0, 0, 1, 0), (0, 0, 0, 1))
    assert determinant(shear) == 1
    assert multiply(shear, prolonged) == multiply(diagonal_blocks, shear)
    pulled_back = multiply(multiply(transpose(shear), energy), shear)
    energy_flux = multiply(pulled_back, prolonged)
    assert energy_flux == transpose(energy_flux)


def prolonged_symbol(metric, tau, k):
    # Freeze u=(1,0,0) and use coordinate gradient variables.
    spatial = tuple(dot(row, k) for row in metric)
    return ((tau, -spatial[0], -spatial[1], 0), (-k[0], tau, 0, 0),
            (-k[1], 0, tau, 0), (0, 0, 0, tau))


def check_tilted_characteristics():
    tilt = (Fraction(1, 12), Fraction(1, 10))
    probe = (Fraction(7, 11), Fraction(-5, 13))
    physical = ((Fraction(1, 4), 0), (0, Fraction(9, 16)))
    metrics = (physical, ((4, 0), (0, 4)), ((9, 0), (0, 9)))
    for metric in metrics:
        assert determinant(prolonged_symbol(metric, 1, tilt)) > 0
        # A det of a linearly tilted 4 × 4 symbol is of degree at most four.
        tau_samples = (Fraction(-3), Fraction(-1, 2), Fraction(0),
                       Fraction(7, 5), Fraction(5))
        for tau in tau_samples:
            k = tuple(a + tau * b for a, b in zip(probe, tilt))
            expected = tau**2 * (tau**2 - spatial_form(metric, k, k))
            assert determinant(prolonged_symbol(metric, tau, k)) == expected

    # An outer-auxiliary normal with k = (1/3,0) is already characteristic.
    assert determinant(prolonged_symbol(metrics[-1], 1, (Fraction(1, 3), 0))) == 0


if __name__ == "__main__":
    check_transverse_shear()
    check_tilted_characteristics()
    print("Exact transverse shear, positive companion energy and tilted factors verified.")
