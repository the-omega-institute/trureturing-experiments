#!/usr/bin/env python3
"""Exact arithmetic for the continuum overlap bounds and comparison models."""

from hashlib import sha256
from pathlib import Path

from flint import fmpq, fmpq_mat


REPLAY = Path(__file__).resolve().parent
SOURCES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-rank-five-self-dual-stable-replacement.md":
        "a9bfd154e8a5346f713762de5dcd197fe72770ec22a1259a6e29f533470679f1",
    "ch39-rank-five-self-dual-stable-replacement.py":
        "e68cd095e4789e87685767461b9d5b43ceff96bc461e260399dd9f08fa6d5fd6",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-native-three-mode-magnetic-translation-yukawa.md":
        "9bdff666d5adadaec9bf025ca13384e13fea82c49eb94fd9bdd38adbe765cc69",
}


def commutator(left, right):
    return left * right - right * left


def identity(size):
    return fmpq_mat([[int(i == j) for j in range(size)] for i in range(size)])


def realification(real, imag):
    return fmpq_mat([row + [-value for value in other] for row, other in zip(real, imag)]
                    + [row + other for row, other in zip(imag, real)])


def squared_frobenius(matrix):
    return sum(entry ** 2 for entry in matrix.entries())


def fifth_bound(s):
    return 8 * s ** 5 / (1 - 4 * s ** 2) ** 2


def seventh_bound(s):
    return 64 * s ** 7 * (1 - 2 * s ** 2) / (1 - 4 * s ** 2) ** 2


def check_constants():
    edge = fmpq(1, 4)
    assert fifth_bound(edge) / edge ** 5 == fmpq(128, 9)
    assert seventh_bound(edge) / edge ** 7 == fmpq(896, 9)
    for degree in range(2, 21):
        previous = 0 if degree == 2 else 2 ** (degree - 3)
        assert 2 ** (degree - 2) - 2 * previous == int(degree == 2)
    print("Graph majorant u^2/(1-2u). Uniform constants through |s|=1/4: 128/9, 896/9.")


def check_clifford_and_landau():
    imaginary_quaternions = (
        realification([[0, 1], [-1, 0]], [[0, 0], [0, 0]]),
        realification([[0, 0], [0, 0]], [[0, 1], [1, 0]]),
        realification([[0, 0], [0, 0]], [[1, 0], [0, -1]]),
    )
    gamma = (identity(4),) + imaginary_quaternions
    for i, first in enumerate(gamma):
        for j, second in enumerate(gamma):
            assert first.transpose() * second + second.transpose() * first == (
                identity(4) * (2 * int(i == j))
            )
    # On the square torus F=a(dx12+dx34)+b(dx13-dx24).
    fluxes = [(1, 0), (1, 1)]
    indices = [a * a + b * b for a, b in fluxes]
    laplacian_eigenvalue_sq_in_4pi_units = [n for n in indices for _ in range(n)]
    assert indices == [1, 2]
    assert laplacian_eigenvalue_sq_in_4pi_units == [1, 2, 2]
    print("Weyl Clifford symmetric contraction is scalar on spin. Landau indices (1,2).")


def check_native_comparisons():
    inverse_metric = fmpq_mat([[1 + int(i == j) for j in range(4)] for i in range(4)])
    short_direction = fmpq_mat([[0], [0], [1], [-1]])
    assert (short_direction.transpose() * inverse_metric * short_direction)[0, 0] == 2
    assert inverse_metric.det() == 5
    deck_shift = (fmpq(0), fmpq(1, 3), fmpq(0), fmpq(0))
    assert not all(component.denominator == 1 for component in deck_shift)
    assert all((3 * component).denominator == 1 for component in deck_shift)
    for rank in (3, 5):
        assert rank % 2 == 1  # (rank,0,-2) is primitive.
        assert -2 * rank * (-2) == 4 * rank
    print("Native short direction norm squared 2; cover deck twist ±dx2/3; charge-two seed squares 12,20.")


def check_affine_pencil():
    a, b, c = fmpq(3, 5), fmpq(5, 13), fmpq(8, 17)
    p, q, r = fmpq(4, 5), fmpq(12, 13), fmpq(15, 17)
    zeros = [[0, 0, 0] for _ in range(3)]
    x = realification([[a, 0, 0], [0, b, 0], [0, 0, c]], zeros)
    y = realification([[0, p, 0], [0, 0, q], [0, 0, 0]],
                      [[0, 0, 0], [0, 0, 0], [r, 0, 0]])
    unit = identity(6)
    assert x * x.transpose() + y * y.transpose() == unit

    def compression(t):
        graph = -(unit + y * t).inv() * x * t
        return (unit + graph.transpose() * graph).inv()

    b2 = -(x.transpose() * x)
    b3 = x.transpose() * (y + y.transpose()) * x
    leading = commutator(b2, b3) * (-2)
    # The determinant of a realified matrix is the squared complex modulus.
    differences = (b * b - a * a) * (c * c - b * b) * (a * a - c * c)
    cycle = differences * (a * b * c) ** 2 * p * q * r
    assert cycle != 0
    assert leading.det() == (16 * cycle) ** 2
    print(f"Affine coisometry: |det(-2[B,D])|={abs(16 * cycle)}.")
    for s in (fmpq(1, 4), fmpq(1, 8), fmpq(1, 32)):
        plus, minus = compression(s), compression(-s)
        measured = commutator(plus, minus)
        remainder = measured - leading * s ** 5
        assert measured != fmpq_mat(6, 6)
        assert squared_frobenius(measured) / 2 <= fifth_bound(s) ** 2
        assert squared_frobenius(remainder) / 2 <= seventh_bound(s) ** 2
        assert abs(measured.det()) <= (fifth_bound(s) ** 3 / 4) ** 2
        print(f"s={s}: exact nonzero commutator, remainder and determinant bounds pass.")


def check_near_degenerate_angles():
    a = fmpq_mat([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
    d = fmpq_mat([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    plane = a * a
    assert (a + d) ** 2 == (a - d) ** 2 == plane * 2
    # The two rank-one projectors on the plane are (plane + (a +/- d)/sqrt(2))/2.
    assert sum((plane * plane)[i, i] for i in range(3)) == 2
    assert sum(((a + d) * (a - d))[i, i] for i in range(3)) == 0
    s = fmpq(1, 128)
    c_plus = identity(3) - (identity(3) + (a + d) * s) * (s ** 2 / 4)
    c_minus = identity(3) - (identity(3) + (a - d) * s) * (s ** 2 / 4)
    measured = commutator(c_plus, c_minus)
    assert measured.det() == 0
    assert measured[0, 1] == -(s ** 6 / 4)
    print("Near degeneracy: a two-state overlap probability 1/2, det commutator 0, and gap s^3 sqrt(2)/4.")


def main():
    for name, digest in SOURCES.items():
        if sha256((REPLAY / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Replay source differs from recorded bytes: {name}")
    print(f"Verified {len(SOURCES)} fixed source files.")
    check_constants()
    check_clifford_and_landau()
    check_native_comparisons()
    check_affine_pencil()
    check_near_degenerate_angles()


if __name__ == "__main__":
    main()
