"""Exact average of the staggered point-split stress at strict CFL."""

from fractions import Fraction as Q
from itertools import product
from math import prod


AXES = range(4)
COMPONENTS = tuple((mu, nu) for mu in AXES for nu in range(mu, 4))
PERIOD = 6
SPACINGS = (Q(1), Q(3), Q(3), Q(3))
SIGNATURE = (-1, 1, 1, 1)
COS = (Q(1), Q(1, 2), Q(-1, 2), Q(-1), Q(-1, 2), Q(1, 2))
SCALED_SIN = (Q(0), Q(1, 2), Q(1, 2), Q(0), Q(-1, 2), Q(-1, 2))
SIGNS = tuple(product((-1, 1), repeat=2))


def sites(*staggered_axes):
    ranges = [
        range(staggered_axes.count(axis) % 2, 2 * PERIOD, 2) for axis in AXES
    ]
    return product(*ranges)


def shift(point, axis, offset):
    moved = list(point)
    moved[axis] = (moved[axis] + offset) % (2 * PERIOD)
    return tuple(moved)


def box(field, point):
    center = field[point]
    return sum(
        SIGNATURE[axis]
        * (field[shift(point, axis, 2)] - 2 * center + field[shift(point, axis, -2)])
        / SPACINGS[axis] ** 2
        for axis in AXES
    )


def mean_stress(field):
    assert all(box(field, point) == 0 for point in sites())
    square = {point: value**2 for point, value in field.items()}
    means = {}
    for mu, nu in COMPONENTS:
        total = Q(0)
        for point in sites(mu, nu):
            opposite = Q(0)
            simultaneous = Q(0)
            for first, second in SIGNS:
                forward = shift(shift(point, mu, first), nu, second)
                backward = shift(shift(point, mu, -first), nu, -second)
                opposite += first * second * field[forward] * field[backward]
                simultaneous += first * second * square[forward]
            stress = (simultaneous - opposite) / (4 * SPACINGS[mu] * SPACINGS[nu])
            if mu == nu:
                stress -= SIGNATURE[mu] * box(square, point) / 4
            total += stress
        means[mu, nu] = total / PERIOD**len(AXES)
    return means


def lorentz_trace(stress):
    return sum(SIGNATURE[mu] * stress[mu, mu] for mu in AXES)


def check_real_field():
    spatial_weights = tuple((SPACINGS[0] / spacing)**2 for spacing in SPACINGS[1:])
    cfl = sum(spatial_weights)
    temporal_sine_square = Q(1, 4)
    spatial_sine_square = Q(3, 4)
    assert cfl == Q(1, 3) and temporal_sine_square == cfl * spatial_sine_square
    timelike_trace = (temporal_sine_square**2 - cfl * spatial_sine_square**2) * 4
    assert timelike_trace == -Q(1, 2)
    speed_squared = (1 - temporal_sine_square / cfl) / (1 - temporal_sine_square)
    assert speed_squared == Q(1, 3)

    field = {
        point: COS[point[0] // 2] * prod(COS[coordinate % PERIOD] for coordinate in point[1:])
        for point in sites()
    }
    mean = mean_stress(field)
    for mu, nu in COMPONENTS:
        expected = Q(3, 64) if mu == nu == 0 else Q(1, 192) if mu == nu else 0
        assert mean[mu, nu] == expected
    assert lorentz_trace(mean) == -Q(1, 32)
    assert mean[1, 1] / mean[0, 0] == speed_squared / 3
    assert lorentz_trace(mean) / 2 == -Q(1, 64)
    print("Real shell: energy 3/64, pressure 1/192, trace -1/32, conformal action -1/64.")


def matrix_product(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def check_pauli_field():
    # The upper 2×2 block carries X and Z. The third state is outside their support.
    x = ((0, 1, 0), (1, 0, 0), (0, 0, 0))
    z = ((1, 0, 0), (0, -1, 0), (0, 0, 0))
    projector = ((1, 0, 0), (0, 1, 0), (0, 0, 0))
    xz, zx = matrix_product(x, z), matrix_product(z, x)
    assert xz != zx
    assert matrix_product(x, x) == matrix_product(z, z) == projector
    assert all(xz[i][j] + zx[i][j] == 0 for i, j in product(range(3), repeat=2))

    cosine = {}
    scaled_sine = {}
    for point in sites():
        # The doubled coordinates encode (π/3)n₀ + (2π/3)Σᵢnᵢ.
        phase = (point[0] // 2 + sum(point[1:])) % PERIOD
        cosine[point] = COS[phase]
        scaled_sine[point] = SCALED_SIN[phase]
    cosine_stress = mean_stress(cosine)
    sine_stress = mean_stress(scaled_sine)
    # The bilocal Jordan cross term of the two profiles vanishes because X∘Z=0.
    # Consequently the exact tensor on the matrix block is this scalar times the projector.
    block_stress = {
        component: cosine_stress[component] + sine_stress[component]
        for component in COMPONENTS
    }
    for mu, nu in COMPONENTS:
        covector_product = Q(3, 4) if mu == nu == 0 else Q(1, 4) if mu == 0 else Q(1, 12)
        assert block_stress[mu, nu] == Q(2, 3) * covector_product
    energy = tuple(tuple(block_stress[0, 0] * entry for entry in row) for row in projector)
    assert tuple(energy[i][i] for i in range(3)) == (Q(1, 2), Q(1, 2), Q(0))
    assert lorentz_trace(block_stress) == -Q(1, 3)
    print("Pauli shell: each active basis state has energy 1/2, and the third has zero stress.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_real_field()
    check_pauli_field()
