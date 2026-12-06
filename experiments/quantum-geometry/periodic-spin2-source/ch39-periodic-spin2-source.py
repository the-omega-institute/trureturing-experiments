"""Check periodic centered-difference source compatibility with exact arithmetic."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


conic = run_path(str(
    Path(__file__).resolve().parents[1]
    / "timelike-ricci-conic"
    / "ch39-timelike-ricci-conic.py"
))
rank = conic["real_rank"]
signature = (-1, 1, 1, 1)
indices = tuple(combinations_with_replacement(range(4), 2))
cells = tuple(product(range(4), repeat=4))


def contract(matrix, vector):
    return tuple(sum(left * right for left, right in zip(row, vector)) for row in matrix)


def symbol(momentum, perturbation):
    raised = tuple(sign * p for sign, p in zip(signature, momentum))
    norm = sum(p * k for p, k in zip(momentum, raised))
    contracted = contract(perturbation, raised)
    trace = sum(k * w for k, w in zip(raised, contracted))
    return tuple(tuple(
        norm * perturbation[i][j]
        - momentum[i] * contracted[j]
        - momentum[j] * contracted[i]
        + (signature[i] * trace if i == j else 0)
        for j in range(4)
    ) for i in range(4))


def basis(i, j):
    return tuple(tuple(int((r, c) in ((i, j), (j, i))) for c in range(4)) for r in range(4))


def shifted(cell, axis, step):
    return tuple((value + step) % 4 if i == axis else value for i, value in enumerate(cell))


def derivative(field, cell, axis):
    return (field(shifted(cell, axis, 1)) - field(shifted(cell, axis, -1))) / 2


def second_derivative(field, cell, axis, other_axis):
    return derivative(lambda point: derivative(field, point, other_axis), cell, axis)


def field_operator(field, cell, i, j):
    def entry(row, col):
        return lambda point: field(point)[row][col]

    wave = sum(signature[k] * second_derivative(entry(i, j), cell, k, k) for k in range(4))
    first = sum(signature[k] * second_derivative(entry(k, j), cell, i, k) for k in range(4))
    second = sum(signature[k] * second_derivative(entry(k, i), cell, j, k) for k in range(4))
    diagonal = 0
    if i == j:
        diagonal = signature[i] * sum(
            signature[k] * signature[l] * second_derivative(entry(k, l), cell, k, l)
            for k, l in product(range(4), repeat=2)
        )
    return -wave + first + second - diagonal


def conserved(field):
    return all(
        sum(signature[k] * derivative(lambda point: field(point)[k][i], cell, k) for k in range(4)) == 0
        for i in range(4) for cell in cells
    )


def field_from_amplitude(amplitude, mode):
    def field(cell):
        return tuple(tuple(Fraction(mode(cell) * value) for value in row) for row in amplitude)
    return field


def check():
    for p in product((-1, 0, 1), repeat=4):
        k = tuple(sign * momentum for sign, momentum in zip(signature, p))
        norm = sum(left * right for left, right in zip(p, k))
        images = [symbol(p, basis(i, j)) for i, j in indices]
        assert all(contract(image, k) == (0, 0, 0, 0) for image in images)
        expected = 6 if norm else 4 if any(p) else 0
        assert rank([[image[i][j] for i, j in indices] for image in images]) == expected
        if p == (1, 1, 0, 0):
            assert all(image[2][2] == image[3][3] and image[2][3] == 0 for image in images)

    values = (1, 0, -1, 0)

    def wave(cell):
        return values[(cell[0] + cell[1]) % 4]

    p = (1, 1, 0, 0)
    compatible_perturbation = basis(0, 0)
    compatible_source = symbol(p, compatible_perturbation)
    assert any(compatible_source[i][j] for i, j in indices)
    incompatible_source = tuple(tuple(
        int(i == j == 2) - int(i == j == 3) for j in range(4)
    ) for i in range(4))
    perturbation = field_from_amplitude(compatible_perturbation, wave)
    compatible = field_from_amplitude(compatible_source, wave)
    incompatible = field_from_amplitude(incompatible_source, wave)
    assert all(
        field_operator(perturbation, cell, i, j) == compatible(cell)[i][j]
        for cell in cells for i, j in indices
    )
    assert conserved(compatible) and conserved(incompatible)
    assert incompatible_source[2][2] != incompatible_source[3][3]

    def checkerboard(cell):
        return (-1) ** cell[0]

    checkerboard_source = field_from_amplitude(basis(0, 0), checkerboard)
    assert conserved(checkerboard_source)
    assert sum(checkerboard(cell) for cell in cells) == 0
    assert all(derivative(lambda point: Fraction(checkerboard(point)), cell, axis) == 0
               for cell in cells for axis in range(4))
    print("All 81 possible centered covectors have the predicted ranks 6, 4, or 0.")
    print("A null conserved source is excluded by its screen polarization, and another is realized exactly.")
    print("A conserved mean-zero checkerboard source is excluded by its zero discrete covector.")


if __name__ == "__main__":
    check()
