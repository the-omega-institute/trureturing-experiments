"""Verify the finite calibration bounds for a five-by-five real flat Gram."""

from fractions import Fraction
from itertools import combinations, product


AXES = range(5)
PAIRS = tuple(combinations(AXES, 2))
LABELS = tuple((i,) for i in AXES) + PAIRS


def test_entry(label, i, j, normalization):
    scale = normalization if len(label) == 2 else 1
    return Fraction(int(i in label and j in label), scale)


def dual_entry(label, i, j, normalization):
    if len(label) == 2:
        return Fraction(normalization, 2) if (i, j) in (label, label[::-1]) else 0
    (axis,) = label
    if i == j:
        return int(i == axis)
    return -Fraction(1, 2) if axis in (i, j) else 0


def verify_basis_and_norms(normalization):
    entries = tuple(product(AXES, repeat=2))
    for dual, test in product(LABELS, repeat=2):
        pairing = sum(
            dual_entry(dual, i, j, normalization) * test_entry(test, i, j, normalization)
            for i, j in entries
        )
        assert pairing == int(dual == test)

    envelope = {
        (i, j): sum(abs(dual_entry(label, i, j, normalization)) for label in LABELS)
        for i, j in entries
    }
    off_diagonal = 1 + Fraction(normalization, 2)
    assert all(envelope[i, j] == (1 if i == j else off_diagonal) for i, j in entries)
    row_sum = sum(envelope[0, j] for j in AXES)
    assert all(sum(envelope[i, j] for j in AXES) == row_sum for i in AXES)
    return row_sum**2, sum(value**2 for value in envelope.values())


def verify_coordinate_example():
    cells = tuple(product(AXES, repeat=2))
    edge = {(0, 1), (1, 0)}
    centered = {
        (p, q): Fraction(int((p[0], q[0]) in edge and (p[1], q[1]) in edge), 2)
        for p, q in product(cells, repeat=2)
    }
    for (i, j), (k, l) in product(cells, repeat=2):
        assert centered[(i, j), (k, l)] == centered[(i, l), (k, j)]
        square = sum(centered[(i, j), cell] * centered[cell, (k, l)] for cell in cells)
        assert square == Fraction(int((i, j) == (k, l) and i < 2 and j < 2), 4)
    assert all(centered[p, p] == 0 for p in cells)
    assert all(sum(centered[(i, j), (k, j)] for j in AXES) == 0 for i, k in product(AXES, repeat=2))
    assert all(sum(centered[(i, j), (i, l)] for i in AXES) == 0 for j, l in product(AXES, repeat=2))
    # The unit product of two plus directions has coefficient 1/2 in four cells.
    supported = tuple(product(range(2), repeat=2))
    expectation = 1 + sum(centered[p, q] / 4 for p, q in product(supported, repeat=2))
    assert expectation == Fraction(3, 2)


def main():
    if not __debug__:
        raise SystemExit("Run this exact replay with Python assertions enabled.")
    radical_upper = Fraction(331663, 100000)
    assert 11 < radical_upper**2
    assert (469 + 6 * radical_upper) / 10 < Fraction(4889, 100)
    for normalization, expected, cutoff in (
        (1, (49, 50), Fraction(1, 22000)),
        (2, (81, 85), Fraction(1, 36000)),
    ):
        operator, frobenius = verify_basis_and_norms(normalization)
        assert (operator, frobenius) == expected
        raw_upper = 25 + (1 + operator * cutoff)**2 * Fraction(2389, 100) + (frobenius * cutoff)**2
        assert raw_upper < 49
        print(f"Normalization {normalization}: error {cutoff} gives raw purity below 49.")
    verify_coordinate_example()
    print("Coordinate-only PPT example has product readout 3/2.")


if __name__ == "__main__":
    main()
