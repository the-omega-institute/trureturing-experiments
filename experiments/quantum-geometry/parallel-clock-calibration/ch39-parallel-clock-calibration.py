"""Check plane-wave metric calibration from null rotations and two marked clocks."""

from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path


conic = run_path(str(
    Path(__file__).resolve().parents[1]
    / "timelike-ricci-conic"
    / "ch39-timelike-ricci-conic.py"
))


def null_rotation(a, b):
    # Basis order is l, e1, e2, k.
    return (
        (1, a, b, Fraction(a * a + b * b, 2)),
        (0, 1, 0, a),
        (0, 0, 1, b),
        (0, 0, 0, 1),
    )


def bilinear(matrix, v, w):
    return sum(matrix[i][j] * v[i] * w[j] for i in range(4) for j in range(4))


def check():
    entries = list(combinations_with_replacement(range(4), 2))
    basis = [
        [[int((i, j) == (a, b) or (j, i) == (a, b)) for j in range(4)] for i in range(4)]
        for a, b in entries
    ]
    metric = ((0, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0), (-1, 0, 0, 0))
    null_square = tuple(tuple(int(i == j == 3) for j in range(4)) for i in range(4))
    rotations = (null_rotation(1, 0), null_rotation(0, -1))
    constraints = [
        [bilinear(matrix, columns[i], columns[j]) - matrix[i][j] for matrix in basis]
        for columns in map(lambda rotation: tuple(zip(*rotation)), rotations)
        for i, j in entries
    ]
    assert conic["real_rank"](constraints) == 8
    for matrix in (metric, null_square):
        for rotation in rotations:
            columns = tuple(zip(*rotation))
            assert all(bilinear(matrix, columns[i], columns[j]) == matrix[i][j] for i, j in entries)

    tangents = ((1, 0, 0, 1), (2, 0, 0, 1))
    sensitivity = [
        [-bilinear(metric, vector, vector), -bilinear(null_square, vector, vector)]
        for vector in tangents
    ]
    assert sensitivity == [[2, -1], [4, -1]]
    assert conic["real_rank"](sensitivity[:1]) == conic["real_rank"](sensitivity[1:]) == 1
    assert conic["real_rank"](sensitivity) == 2
    for (alpha, beta), expected in (
        ((1, 0), (2, 4)),
        ((Fraction(7, 2), 5), (2, 9)),
    ):
        t1_sq, t2_sq = (u * alpha + v * beta for u, v in sensitivity)
        assert (t1_sq, t2_sq) == expected
        recovered_alpha = Fraction(t2_sq - t1_sq, 2)
        recovered_beta = 2 * recovered_alpha - t1_sq
        assert (recovered_alpha, recovered_beta) == (alpha, beta)

    half_phase = Fraction(3 - 2, 2)
    sine_lower = half_phase - half_phase**3 / 6
    assert sine_lower == Fraction(23, 48)
    assert (1 - sine_lower) / 2 == Fraction(25, 96)
    print("Two null rotations leave a two-dimensional space of compatible symmetric forms.")
    print("One marked clock agrees. The second yields squared times 4 and 9 and resolves the metric.")


if __name__ == "__main__":
    check()
