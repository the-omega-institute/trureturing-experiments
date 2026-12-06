"""Exact checks for the common-clock defect of two unipotent spin holonomies."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

previous_path = (
    Path(__file__).resolve().parent.parent
    / "null-holonomy-clock"
    / "ch39-null-holonomy-clock.py"
)
previous = run_path(str(previous_path))
Gaussian = previous["Gaussian"]
adjoint = previous["adjoint"]
congruence = previous["congruence"]
determinant = previous["determinant"]
hermitian = previous["hermitian"]
multiply = previous["multiply"]
shear = previous["shear"]

IDENTITY = hermitian(Q(1), Gaussian(), Q(1))
ONE = Gaussian(Q(1))


def subtract(left, right):
    return tuple(
        tuple(value - old for value, old in zip(row, original))
        for row, original in zip(left, right)
    )


def inverse_det_one(matrix):
    assert determinant(matrix) == ONE
    return (
        (matrix[1][1], matrix[0][1].scale(-1)),
        (matrix[1][0].scale(-1), matrix[0][0]),
    )


def trace(matrix):
    return matrix[0][0] + matrix[1][1]


def norm_parameter(spin, form):
    assert form == adjoint(form)
    det = determinant(form)
    assert det.imag == 0 and det.real > 0 and form[0][0].real > 0
    returned = congruence(adjoint(inverse_det_one(spin)), form)
    assert determinant(returned) == det
    # For det(returned - λ form)/det(form), evaluating at λ=1 gives -q.
    value = determinant(subtract(returned, form))
    assert value.imag == 0 and value.real <= 0
    return -value.real / det.real


def conjugate(matrix, change, inverse):
    return multiply(change, multiply(matrix, inverse))


def check_distinct_lines():
    a = Gaussian(Q(9, 5), Q(12, 5))
    b = Gaussian(Q(9, 20), Q(12, 20))
    first = shear(a)
    second = adjoint(shear(b.conjugate()))
    first_nilpotent = subtract(first, IDENTITY)
    second_nilpotent = subtract(second, IDENTITY)
    invariant = trace(multiply(first_nilpotent, second_nilpotent))
    assert invariant == a * b
    bound = Q(9, 4)
    assert invariant.norm_squared() == bound**2

    optimum = hermitian(Q(1, 2), Gaussian(), Q(2))
    farther_diagonal = hermitian(Q(1, 3), Gaussian(), Q(3))
    oblique = hermitian(Q(1, 2), Gaussian(Q(1, 3), Q(1, 4)), Q(2))
    change = shear(Gaussian(Q(2, 3), Q(-3, 5)))
    inverse = inverse_det_one(change)
    new_first = conjugate(first, change, inverse)
    new_second = conjugate(second, change, inverse)
    assert new_second != second
    assert trace(multiply(subtract(new_first, IDENTITY), subtract(new_second, IDENTITY))) == invariant

    for form in (optimum, IDENTITY, farther_diagonal, oblique):
        top = form[0][0].real
        bottom = form[1][1].real
        det = determinant(form).real
        q_first = norm_parameter(first, form)
        q_second = norm_parameter(second, form)
        assert q_first == a.norm_squared() * top**2 / det
        assert q_second == b.norm_squared() * bottom**2 / det
        assert q_first * q_second == invariant.norm_squared() * (top * bottom / det)**2
        assert max(q_first, q_second) >= bound
        assert (max(q_first, q_second) == bound) == (form == optimum)

        new_form = congruence(adjoint(inverse), form)
        assert norm_parameter(new_first, new_form) == q_first
        assert norm_parameter(new_second, new_form) == q_second

    q_first, q_second = (norm_parameter(spin, optimum) for spin in (first, second))
    assert q_first == q_second == bound
    assert Q(4) + Q(1, 4) == 2 + bound
    assert Q(4) * Q(1, 4) == 1
    print("Distinct lines attain q = 9/4 and worst relative squared-norm defect 3.")


def check_same_line():
    first = shear(Gaussian(Q(1), Q(1)))
    second = shear(Gaussian(Q(1), Q(-2)))
    assert trace(multiply(subtract(first, IDENTITY), subtract(second, IDENTITY))) == Gaussian()
    for r in (Q(1), Q(2), Q(5), Q(20)):
        form = hermitian(1 / r**2, Gaussian(), r**2)
        assert determinant(form) == ONE
        q_first, q_second = (norm_parameter(spin, form) for spin in (first, second))
        assert q_first == 2 / r**4
        assert q_second == 5 / r**4
    print("Coincident lines give positive defects tending to zero along the tested family.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_distinct_lines()
    check_same_line()
