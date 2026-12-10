"""Replay the first-five-coordinate octonion Gram and its fixed local filters."""

from fractions import Fraction
from itertools import product


# Canonical MonsterTwistedOctonionNorm.mul on e0 through e4.
# An entry ±(k + 1) represents ±e_k.
OCTONION_TABLE = (
    (1, 2, 3, 4, 5),
    (2, -1, 4, -3, 6),
    (3, -4, -1, 2, 7),
    (4, 3, -2, -1, 8),
    (5, -6, -7, -8, -1),
)


def gram(real, imag):
    """Adjoint times matrix using integer real and imaginary parts."""
    columns = tuple(zip(zip(*real), zip(*imag)))
    return [
        [
            (
                sum(x * y + u * v for x, u, y, v in zip(a, b, c, d)),
                sum(x * v - u * y for x, u, y, v in zip(a, b, c, d)),
            )
            for c, d in columns
        ]
        for a, b in columns
    ]


def main():
    # Numerators of the two 5×2 isometries, with common denominator sqrt(2).
    alice_real = ((1, 0), (0, 0), (0, 1), (0, 0), (0, 0))
    alice_imag = ((0, 0), (1, 0), (0, 0), (0, 1), (0, 0))
    bob_real = ((0, 1), (0, 0), (1, 0), (0, 0), (0, 0))
    bob_imag = ((0, 0), (0, 1), (0, 0), (-1, 0), (0, 0))
    twice_identity = [[(2, 0), (0, 0)], [(0, 0), (2, 0)]]
    for real, imag in ((alice_real, alice_imag), (bob_real, bob_imag)):
        if gram(real, imag) != twice_identity:
            raise ArithmeticError("A local filter numerator failed the isometry check")

    inputs = tuple(product(range(5), repeat=2))
    outputs = tuple(product(range(2), repeat=2))
    signed_labels = [OCTONION_TABLE[i][j] for i, j in inputs]
    raw_trace = len(signed_labels)  # Each column of G is a signed unit vector.
    multiplicities = [sum(abs(label) == k for label in signed_labels) for k in range(1, 9)]
    raw_squared_trace = sum(count * count for count in multiplicities)
    if (raw_trace, raw_squared_trace) != (25, 89):
        raise ArithmeticError("The octonion Gram fixture has different trace invariants")

    def raw_gram(i, j, k, ell):
        left, right = OCTONION_TABLE[i][j], OCTONION_TABLE[k][ell]
        return (1 if left == right else -1) if abs(left) == abs(right) else 0

    for (i, j), (k, ell) in product(inputs, repeat=2):
        value = raw_gram(i, j, k, ell)
        partial_transpose = raw_gram(i, ell, k, j)
        if value + partial_transpose != 2 * ((i, j) == (k, ell)):
            raise ArithmeticError("The octonion Gram failed the product-readout complement identity")

    # Evaluate G(A0 ⊗ B0) on all four columns and all eight factor coordinates.
    re = [[0] * len(outputs) for _ in range(8)]
    im = [[0] * len(outputs) for _ in range(8)]
    for (i, j), label in zip(inputs, signed_labels):
        k = abs(label) - 1
        sign = 1 if label > 0 else -1
        for col, (a, b) in enumerate(outputs):
            ar, ai = alice_real[i][a], alice_imag[i][a]
            br, bi = bob_real[j][b], bob_imag[j][b]
            re[k][col] += sign * (ar * br - ai * bi)
            im[k][col] += sign * (ar * bi + ai * br)
    w = [0, 1, -1, 0]
    expected_real = [[2 * x if k == 0 else 0 for x in w] for k in range(8)]
    expected_imag = [[2 * x if k == 1 else 0 for x in w] for k in range(8)]
    if re != expected_real or im != expected_imag:
        raise ArithmeticError("The filtered factor differs from 2(e0 + i e1)wᵀ")

    # Squaring the joint isometry's denominator 2 and dividing by tr(G†G) gives 100.
    raw_output = gram(re, im)
    sign_matrix = [[x * y for y in w] for x in w]
    if raw_output != [[(8 * x, 0) for x in row] for row in sign_matrix]:
        raise ArithmeticError("The output Gram differs from 8ww† before normalization")
    success_matrix = [[Fraction(x, 4 * raw_trace) for x, _ in row] for row in raw_output]
    probability = sum(success_matrix[j][j] for j in range(4))
    conditional = [[entry / probability for entry in row] for row in success_matrix]
    if probability != Fraction(4, 25) or conditional != [
        [Fraction(x, 2) for x in row] for row in sign_matrix
    ]:
        raise ArithmeticError("The herald probability or normalized singlet differs")
    print(f"PASS trace={raw_trace} squared_trace={raw_squared_trace} joint_herald={probability}")
    for row in conditional:
        print(" ".join(map(str, row)))


if __name__ == "__main__":
    main()
