"""Exact Fourier diagonalization jets for the curved axial vector model."""

from fractions import Fraction as Q
from math import comb


ORDER = 4
SIZE = 4
ZERO = (Q(0),) * (ORDER + 1)
ONE = (Q(1),) + ZERO[1:]


def jet_add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def jet_scale(scale, jet):
    return tuple(scale * value for value in jet)


def jet_product(left, right):
    return tuple(
        sum(left[i] * right[n - i] for i in range(n + 1))
        for n in range(ORDER + 1)
    )


def jet_derivative(jet):
    return tuple(n * jet[n] for n in range(1, ORDER + 1)) + (Q(0),)


def matrix_at(entries):
    return [[entries(i, j) for j in range(SIZE)] for i in range(SIZE)]


def matrix_add(left, right):
    return matrix_at(lambda i, j: jet_add(left[i][j], right[i][j]))


def matrix_product(left, right):
    def entry(i, j):
        result = ZERO
        for k in range(SIZE):
            result = jet_add(result, jet_product(left[i][k], right[k][j]))
        return result

    return matrix_at(entry)


def matrix_negative(matrix):
    return matrix_at(lambda i, j: jet_scale(-1, matrix[i][j]))


def matrix_derivative(matrix):
    return matrix_at(lambda i, j: jet_derivative(matrix[i][j]))


def model_coefficients():
    speeds = (Q(1, 2), Q(2, 3))
    signed_speeds = speeds + tuple(-speed for speed in speeds)
    # With u=eta+1, the curvature coefficient b=(1-u)^(-2).
    axial_scale = tuple(Q(n + 1) for n in range(ORDER + 1))
    axial_scale_sq = tuple(Q(comb(n + 3, 3)) for n in range(ORDER + 1))
    mixing = jet_scale(Q(1, 3), axial_scale)
    coupling = [[ZERO, mixing], [ZERO, ZERO]]

    def first(i, j):
        row, col = i % 2, j % 2
        sign = 1 if i // 2 == j // 2 else -1
        transpose = jet_scale(Q(sign, 2), coupling[col][row])
        scaled = jet_scale(-speeds[row] / (2 * speeds[col]), coupling[row][col])
        return jet_add(transpose, scaled)

    lower_masses = (
        jet_scale(Q(7, 2), axial_scale),
        jet_add(jet_scale(2, axial_scale_sq), jet_product(mixing, mixing)),
    )

    def second(i, j):
        if i % 2 != j % 2:
            return ZERO
        sign = 1 if i < 2 else -1
        return jet_scale(sign / (2 * speeds[i % 2]), lower_masses[i % 2])

    # In h=1/(i K), the generator is -D/h + B0 + h B1.
    return signed_speeds, matrix_at(first), matrix_at(second)


def recurrence():
    speeds, b0, b1 = model_coefficients()
    change = [matrix_at(lambda i, j: ONE if i == j else ZERO)]
    diagonal = []
    known_orders = []

    for order in range(3):
        known = matrix_add(matrix_derivative(change[order]),
                           matrix_negative(matrix_product(b0, change[order])))
        if order > 0:
            known = matrix_add(known, matrix_negative(matrix_product(b1, change[order - 1])))
        for prev in range(1, order + 1):
            known = matrix_add(known, matrix_product(change[prev], diagonal[order - prev]))
        diagonal.append(matrix_at(lambda i, j: jet_scale(-1, known[i][i]) if i == j else ZERO))
        change.append(matrix_at(
            lambda i, j: jet_scale(-1 / (speeds[i] - speeds[j]), known[i][j])
            if i != j else ZERO
        ))
        known_orders.append(known)

    for order in range(3):
        # Compute T' + T G - B T in each power of h, including the [D,T] term.
        defect = matrix_derivative(change[order])
        for prev in range(order + 1):
            defect = matrix_add(defect, matrix_product(change[prev], diagonal[order - prev]))
        defect = matrix_add(defect, matrix_negative(matrix_product(b0, change[order])))
        if order:
            defect = matrix_add(defect, matrix_negative(matrix_product(b1, change[order - 1])))
        commutator = matrix_at(
            lambda i, j: jet_scale(speeds[i] - speeds[j], change[order + 1][i][j])
        )
        assert defect == matrix_add(known_orders[order], diagonal[order])
        assert matrix_add(defect, commutator) == matrix_at(lambda i, j: ZERO)

    assert diagonal[0] == matrix_at(lambda i, j: ZERO)
    assert change[1][0][1][0] == Q(3, 4)
    assert change[1][0][3][0] == -Q(3, 28)
    assert change[1][0][1][1] == Q(3, 2)
    assert diagonal[1][0][0][0] != 0
    assert change[3][0][3][0] != 0
    print("Signed speeds, exact curved coefficient jets and three Sylvester steps verified.")


if __name__ == "__main__":
    recurrence()
