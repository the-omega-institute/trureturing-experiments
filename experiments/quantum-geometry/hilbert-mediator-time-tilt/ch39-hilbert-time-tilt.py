"""Exact small-tilt energy and inverse at a real companion crossing."""

from fractions import Fraction
from math import prod


DIMENSION = 3
IDENTITY = tuple(tuple(Fraction(i == j) for j in range(DIMENSION))
                 for i in range(DIMENSION))


def transpose(matrix):
    return tuple(zip(*matrix))


def combine(left, right, scale=1):
    return tuple(tuple(a + scale * b for a, b in zip(row, other))
                 for row, other in zip(left, right))


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column)) for column in transpose(right))
                 for row in left)


def inverse(matrix):
    rows = [[Fraction(value) for value in (*row, *basis)]
            for row, basis in zip(matrix, IDENTITY)]
    for j in range(DIMENSION):
        index = next(i for i in range(j, DIMENSION) if rows[i][j])
        rows[index], rows[j] = rows[j], rows[index]
        pivot = rows[j][j]
        rows[j] = [value / pivot for value in rows[j]]
        for i in range(DIMENSION):
            if i != j:
                rows[i] = [a - rows[i][j] * b for a, b in zip(rows[i], rows[j])]
    return tuple(tuple(row[DIMENSION:]) for row in rows)


def scale(matrix, factor):
    return tuple(tuple(factor * value for value in row) for row in matrix)


def pencil(q1, q2, scalar_speed):
    return ((q1, q2, 0), (q2, -q1, 0), (0, 0, scalar_speed * q1))


def spectral_projector(matrix, root, spectrum):
    projector = IDENTITY
    for other in spectrum:
        if other != root:
            projector = multiply(projector, combine(matrix, IDENTITY, -other))
    denom = prod(root - other for other in spectrum if other != root)
    return scale(projector, 1 / denom)


def check_tilt(scalar_speed):
    shear = ((1, 0, Fraction(1, 6)), (0, 1, 0), (0, 0, 1))
    undo = inverse(shear)
    beta = Fraction(7, 25)
    spatial = multiply(multiply(shear, pencil(1, 0, scalar_speed)), undo)
    change_time = multiply(multiply(shear, pencil(0, beta, scalar_speed)), undo)
    temporal = combine(IDENTITY, change_time, -1)
    tilted = multiply(inverse(temporal), spatial)
    wave = Fraction(25, 24)
    spectrum = tuple(sorted({-wave, wave, scalar_speed}))

    def full_form(root):
        compact_direction = pencil(1, beta * root, scalar_speed)
        angular_weight = Fraction(1, 10) / (1 + (beta * root)**2)
        weight = combine(IDENTITY, compact_direction, angular_weight)
        flat_symmetrizer = multiply(multiply(transpose(undo), weight), undo)
        return multiply(flat_symmetrizer, temporal)

    for probe in (*spectrum, Fraction(0), Fraction(4, 3), Fraction(-1, 4)):
        full_pencil = combine(scale(IDENTITY, probe), tilted, -1)
        flux = multiply(full_form(probe), full_pencil)
        assert flux == transpose(flux)

    energy = scale(IDENTITY, 0)
    energy_left = scale(IDENTITY, 0)
    inverse_left = scale(IDENTITY, 0)
    entire_space = scale(IDENTITY, 0)
    for root in spectrum:
        projection = spectral_projector(tilted, root, spectrum)
        assert multiply(tilted, projection) == scale(projection, root)
        f = full_form(root)
        compressed = multiply(multiply(transpose(projection), f), projection)
        left = multiply(transpose(f), projection)
        assert compressed == left
        energy = combine(energy, compressed)
        energy_left = combine(energy_left, left)
        inverse_left = combine(inverse_left, multiply(inverse(transpose(f)), transpose(projection)))
        entire_space = combine(entire_space, projection)

    assert entire_space == IDENTITY
    assert energy == energy_left == transpose(energy)
    assert multiply(inverse_left, energy) == multiply(energy, inverse_left) == IDENTITY
    flux = multiply(energy, tilted)
    assert flux == transpose(flux)
    assert energy[0][0] > 0
    assert energy[0][0] * energy[1][1] - energy[0][1]**2 > 0
    assert inverse_left[-1][-1] > 0


if __name__ == "__main__":
    for extra_wave in (Fraction(25, 24), Fraction(5, 6), Fraction(21, 20)):
        check_tilt(extra_wave)
    print("Exact full-frequency symmetry, crossing-safe energy and inverse verified.")
