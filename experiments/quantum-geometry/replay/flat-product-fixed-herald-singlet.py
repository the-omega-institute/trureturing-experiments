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



def filtered_gram(alice_real, alice_imag, bob_real, bob_imag):
    """Gram of the filtered product columns, using their integer numerators."""
    outputs = tuple(product(range(len(alice_real[0])), range(len(bob_real[0]))))
    real = [[0] * len(outputs) for _ in range(8)]
    imag = [[0] * len(outputs) for _ in range(8)]
    for i, j in product(range(5), repeat=2):
        label = OCTONION_TABLE[i][j]
        row = abs(label) - 1
        sign = 1 if label > 0 else -1
        for column, (a, b) in enumerate(outputs):
            ar, ai = alice_real[i][a], alice_imag[i][a]
            br, bi = bob_real[j][b], bob_imag[j][b]
            real[row][column] += sign * (ar * br - ai * bi)
            imag[row][column] += sign * (ar * bi + ai * br)
    return gram(real, imag)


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

    quaternion_sign = (1, -1, -1, -1)
    if any(abs(OCTONION_TABLE[i][j]) > 4 for i, j in product(range(4), repeat=2)):
        raise ArithmeticError("Quaternion products leave the four-plane")
    for i in range(4):
        if OCTONION_TABLE[i][4] != i + 5 or OCTONION_TABLE[4][i] != quaternion_sign[i] * (i + 5):
            raise ArithmeticError("The signed table disagrees with the complementary product identity")
    if OCTONION_TABLE[4][4] != -1:
        raise ArithmeticError("The fifth basis vector does not square to minus one")

    # Conjugate success maps use the opposite signs in the imaginary numerators.
    w_singlet = (0, 1, -1, 0)
    w_parallel = (1, 0, 0, 1)
    total = Fraction(0)
    for alice_sign, bob_sign in product((1, -1), repeat=2):
        alice_flag_imag = tuple(tuple(alice_sign * x for x in row) for row in alice_imag)
        bob_flag_imag = tuple(tuple(bob_sign * x for x in row) for row in bob_imag)
        expected = w_singlet if alice_sign == bob_sign else w_parallel
        product_output = filtered_gram(alice_real, alice_flag_imag, bob_real, bob_flag_imag)
        if product_output != [[(8 * x * y, 0) for y in expected] for x in expected]:
            raise ArithmeticError("The branch differs from its predicted Bell state")
        probability = sum(Fraction(product_output[j][j][0], 4 * raw_trace) for j in range(4))
        if probability != Fraction(4, 25):
            raise ArithmeticError("A successful pair differs from 4/25")
        total += probability

        # J sends e0 to e1 and e1 to -e0. Each wing uses it on its own minus outcome.
        corrected = [0] * len(outputs)
        for col, (a, b) in enumerate(outputs):
            image_a, sign_a = (a, 1) if alice_sign == 1 else (1 - a, (-1)**a)
            image_b, sign_b = (b, 1) if bob_sign == 1 else (1 - b, (-1)**b)
            corrected[2 * image_a + image_b] = sign_a * sign_b * expected[col]
        if tuple(corrected) not in (w_singlet, tuple(-x for x in w_singlet)):
            raise ArithmeticError("The local corrections failed to produce a singlet")

    # A filter and its conjugate span precisely the first four coordinates.
    for real, imag in ((alice_real, alice_imag), (bob_real, bob_imag)):
        for i, j in product(range(5), repeat=2):
            value = sum(real[i][k]*real[j][k] + imag[i][k]*imag[j][k] for k in range(2))
            if value != (1 if i == j and i < 4 else 0):
                raise ArithmeticError("The two local success effects do not sum to the four-plane projection")

    if total != Fraction(16, 25):
        raise ArithmeticError("The four-branch aggregate differs from 16/25")
    failure_real = ((0,), (0,), (0,), (0,), (1,))
    failure_imag = ((0,),) * 5
    failure_pair = filtered_gram(failure_real, failure_imag, failure_real, failure_imag)
    reject_total = Fraction(failure_pair[0][0][0], raw_trace)
    if reject_total != Fraction(1, 25):
        raise ArithmeticError("The double failure probability differs from 1/25")
    for sign in (1, -1):
        alice_flag_imag = tuple(tuple(sign * x for x in row) for row in alice_imag)
        bob_flag_imag = tuple(tuple(sign * x for x in row) for row in bob_imag)
        for output in (
            filtered_gram(alice_real, alice_flag_imag, failure_real, failure_imag),
            filtered_gram(failure_real, failure_imag, bob_real, bob_flag_imag),
        ):
            probability = sum(Fraction(output[j][j][0], 2 * raw_trace) for j in range(2))
            if probability != Fraction(2, 25):
                raise ArithmeticError("A single failure probability differs from 2/25")
            reject_total += probability
    if total + reject_total != 1:
        raise ArithmeticError("The nine flag probabilities do not sum to one")

    # Both ranges can use the fifth basis vector on a positive accepted branch.
    mixed_real = ((1, 0), (0, 0), (0, 0), (0, 0), (0, 1))
    mixed_imag = ((0, 0), (1, 0), (0, 1), (0, 0), (0, 0))
    conjugation = (*quaternion_sign, -1)
    partner_real = tuple(tuple(sign * x for x in row) for sign, row in zip(conjugation, mixed_real))
    partner_imag = tuple(tuple(sign * x for x in row) for sign, row in zip(conjugation, mixed_imag))
    if gram(mixed_real, mixed_imag) != twice_identity or gram(partner_real, partner_imag) != twice_identity:
        raise ArithmeticError("The two fifth-coordinate filters fail the isometry check")
    mixed_output = filtered_gram(mixed_real, mixed_imag, partner_real, partner_imag)
    if mixed_output != [[(4 * x * y, 0) for y in w_singlet] for x in w_singlet]:
        raise ArithmeticError("The fifth-coordinate witness failed to give a singlet")
    mixed_probability = sum(Fraction(mixed_output[j][j][0], 4 * raw_trace) for j in range(4))
    if mixed_probability != Fraction(2, 25):
        raise ArithmeticError("The fifth-coordinate witness probability differs from 2/25")
    print(f"PASS reject={reject_total} fifth_coordinate_branch={mixed_probability}")
    print(f"PASS trace={raw_trace} squared_trace={raw_squared_trace} one_branch=4/25 four_branches={total}")
    for x in w_singlet:
        print(" ".join(str(Fraction(x * y, 2)) for y in w_singlet))


if __name__ == "__main__":
    main()
