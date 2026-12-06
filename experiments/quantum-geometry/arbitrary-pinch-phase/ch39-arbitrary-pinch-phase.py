"""Exact coherent-phase threshold for computational pinching."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


GEOMETRY = Path(__file__).resolve().parent.parent
clock = run_path(str(GEOMETRY / "null-holonomy-clock" / "ch39-null-holonomy-clock.py"))
comparison = run_path(str(GEOMETRY / "whitening-entanglement" / "ch39-whitening-entanglement.py"))
Gaussian = clock["Gaussian"]
adjoint = clock["adjoint"]
det2 = clock["determinant"]
blocks = comparison["blocks"]
partial_transpose = comparison["path_partial_transpose"]
ZERO = Gaussian()
ONE = Gaussian(Q(1))


def exact_matrix(matrix):
    return tuple(tuple(Gaussian(Q(entry)) for entry in row) for row in matrix)


def multiply(left, right):
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), ZERO) for column in zip(*right))
        for row in left
    )


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(row, other)) for row, other in zip(left, right))


def scale(matrix, coefficient):
    return tuple(tuple(coefficient * entry for entry in row) for row in matrix)


def real_scale(matrix, coefficient):
    return scale(matrix, Gaussian(coefficient))


def conjugate(change, matrix):
    return multiply(change, multiply(matrix, adjoint(change)))


def verify_case(a, u, filter_side, normalization, eigenbasis, maximum, phase, retained):
    identity = exact_matrix(((1, 0), (0, 1)))
    zero_matrix = real_scale(identity, Q(0))
    assert multiply(u, u) == identity and adjoint(u) == u
    assert multiply(filter_side, u) == multiply(u, filter_side)
    assert phase.norm_squared() == 1
    b = conjugate(u, a)
    a_filtered = real_scale(conjugate(filter_side, a), normalization)
    b_filtered = real_scale(conjugate(filter_side, b), normalization)
    assert add(a_filtered, b_filtered) == real_scale(identity, Q(2))

    # Work without the global 1/2 until evaluating the partial-transpose eigenvalue.
    cross = scale(multiply(a, u), phase.conjugate())
    controlled = blocks(a, cross, adjoint(cross), b)
    swap = blocks(zero_matrix, identity, identity, zero_matrix)
    identity_weight = (1 + retained) / 2
    swap_weight = (1 - retained) / 2
    pinched = add(real_scale(controlled, identity_weight),
                  real_scale(conjugate(swap, controlled), swap_weight))
    side_change = blocks(filter_side, zero_matrix, zero_matrix, filter_side)
    filtered = real_scale(conjugate(side_change, partial_transpose(pinched)), normalization)
    reduced = conjugate(blocks(identity, zero_matrix, zero_matrix, u), filtered)

    bias = add(a_filtered, real_scale(identity, Q(-1)))
    common = add(identity, real_scale(bias, retained))
    alpha = Gaussian(phase.real, retained * phase.imag)
    beta = Gaussian(retained * phase.real, phase.imag)
    off_diagonal = add(scale(identity, alpha), scale(bias, beta.scale(-1)))
    assert reduced == blocks(common, off_diagonal, adjoint(off_diagonal), common)

    extremum = (maximum - 1) / (maximum + 1)
    for ray, eigenvalue in zip(eigenbasis, (-extremum, extremum)):
        column = tuple((Gaussian(Q(x)),) for x in ray)
        assert multiply(bias, column) == real_scale(column, eigenvalue)
        diagonal_entry = Gaussian(1 + retained * eigenvalue)
        cross_entry = alpha - beta.scale(eigenvalue)
        block = ((diagonal_entry, cross_entry), (cross_entry.conjugate(), diagonal_entry))
        determinant = 4 * retained * eigenvalue + (
            (1 - retained**2) * (1 - eigenvalue**2) * phase.imag**2
        )
        assert det2(block) == Gaussian(determinant)
        assert diagonal_entry.real > 0

    lowest = 4 * retained * (-extremum) + (
        (1 - retained**2) * (1 - extremum**2) * phase.imag**2
    )
    criterion = (1 - retained**2) * maximum * phase.imag**2 - retained * (maximum**2 - 1)
    assert lowest == 4 * criterion / (maximum + 1)**2
    return lowest


def main():
    rational_phase = Gaussian(Q(4, 5), Q(3, 5))
    quadrature = Gaussian(Q(0), Q(1))
    a = exact_matrix(comparison["A"])
    u = exact_matrix(comparison["U"])
    filter_side = exact_matrix(((Q(1, 2), 0), (0, 1)))
    for phase, expected in ((rational_phase, Q(-32, 75)), (quadrature, Q(0))):
        assert verify_case(a, u, filter_side, Q(5), ((1, -1), (1, 1)),
                           Q(3), phase, Q(1, 3)) == expected
    print("M=3, eta=2/3: the phase (4+3i)/5 gives a negative determinant; phase i gives zero.")

    equal_case = exact_matrix(((Q(5, 7), 0), (0, Q(2, 7))))
    swap = exact_matrix(((0, 1), (1, 0)))
    identity = exact_matrix(((1, 0), (0, 1)))
    cases = ((Q(1, 7), 1), (Q(1, 6), 0), (Q(1, 5), -1))
    for retained, sign in cases:
        determinant = verify_case(equal_case, swap, identity, Q(2), ((0, 1), (1, 0)),
                                  Q(5, 2), rational_phase, retained)
        assert (determinant > 0) - (determinant < 0) == sign
    print("M=5/2, phase (4+3i)/5: eta=5/6 gives exact equality and nearby strengths straddle it.")

    uniform = exact_matrix(((Q(1, 2), 0), (0, Q(1, 2))))
    for phase in (ONE, rational_phase, quadrature):
        for retained in (Q(0), Q(1, 3), Q(1)):
            assert verify_case(uniform, swap, identity, Q(2), ((0, 1), (1, 0)),
                               Q(1), phase, retained) == (1 - retained**2) * phase.imag**2
    print("Coincident clocks satisfy the threshold at both endpoints and three tested phases.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact replay with Python assertions enabled.")
    main()
