"""Exact readout checks for the determinant-one clock selected by a spin marginal."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path


previous = run_path(str(
    Path(__file__).resolve().parent.parent
    / "null-holonomy-clock"
    / "ch39-null-holonomy-clock.py"
))
Gaussian = previous["Gaussian"]
adjoint = previous["adjoint"]
congruence = previous["congruence"]
determinant = previous["determinant"]
hermitian = previous["hermitian"]
multiply = previous["multiply"]
shear = previous["shear"]

ZERO = Gaussian()
ONE = Gaussian(Q(1))
IDENTITY = hermitian(Q(1), ZERO, Q(1))
SPIN_ZERO = hermitian(Q(1), ZERO, Q(0))


def scale(matrix, scalar):
    return tuple(tuple(value.scale(scalar) for value in row) for row in matrix)


def subtract(left, right):
    return tuple(
        tuple(a - b for a, b in zip(left_row, right_row))
        for left_row, right_row in zip(left, right)
    )


def trace(matrix):
    result = sum((row[i] for i, row in enumerate(matrix)), ZERO)
    assert result.imag == 0
    return result.real


def adjugate(matrix):
    return (
        (matrix[1][1], matrix[0][1].scale(-1)),
        (matrix[1][0].scale(-1), matrix[0][0]),
    )


def clock(marginal):
    det = determinant(marginal)
    assert adjoint(marginal) == marginal
    assert marginal[0][0].real > 0 and det.imag == 0 and det.real > 0
    root = Q(isqrt(det.real.numerator), isqrt(det.real.denominator))
    assert root**2 == det.real
    return scale(adjugate(marginal), 1 / root)


def projector(metric, direction):
    column = tuple((entry,) for entry in direction)
    row = multiply(adjoint(column), metric)
    normalization = multiply(row, column)[0][0]
    assert normalization.imag == 0 and normalization.real > 0
    return scale(
        tuple(tuple(value * entry for entry in row[0]) for value in direction),
        1 / normalization.real,
    )


def probability(marginal, metric, effect):
    return trace(multiply(metric, congruence(effect, marginal))) / trace(
        multiply(metric, marginal)
    )


def diagonal_witness(ratio):
    denominator = 1 + ratio**2
    return hermitian(ratio**2 / denominator, ZERO, 1 / denominator)


def verify_readouts():
    marginal = diagonal_witness(Q(2))
    form = clock(marginal)
    assert form == hermitian(Q(1, 2), ZERO, Q(2))
    assert determinant(form) == ONE
    assert multiply(marginal, form) == scale(IDENTITY, Q(2, 5))

    amplitude = Gaussian(Q(3, 5), Q(4, 5))
    changed_frame = shear(amplitude)
    inverse = adjugate(changed_frame)
    assert determinant(changed_frame) == ONE
    raw = congruence(changed_frame, marginal)
    normalizer = trace(raw)
    assert normalizer == Q(6, 5)
    moved = scale(raw, 1 / normalizer)
    moved_form = clock(moved)
    assert moved_form == congruence(adjoint(inverse), form)
    assert multiply(moved, moved_form) == scale(IDENTITY, Q(1, 3))
    initial_weight = trace(multiply(form, marginal))
    moved_weight = trace(multiply(moved_form, moved))
    assert initial_weight == Q(4, 5) and moved_weight == initial_weight / normalizer == Q(2, 3)

    for direction in ((ONE, ZERO), (ZERO, ONE), (ONE, amplitude)):
        effect = projector(form, direction)
        transported = multiply(changed_frame, multiply(effect, inverse))
        direct = projector(moved_form, tuple(
            row[0] for row in multiply(changed_frame, tuple((entry,) for entry in direction))
        ))
        assert direct == transported
        for state, metric, detector in ((marginal, form, effect), (moved, moved_form, direct)):
            assert multiply(detector, detector) == detector
            assert multiply(adjoint(detector), metric) == multiply(metric, detector)
            assert probability(state, metric, detector) == Q(1, 2)
            assert probability(state, metric, subtract(IDENTITY, detector)) == Q(1, 2)

    print("Complex SL(2,C) shear preserves the selected clock covariance and both 1/2 outcomes.")
    print("Normalized congruence changes the weighted trace from 4/5 to 2/3.")


def verify_boundary():
    shear_amplitude = Gaussian(Q(3, 5), Q(4, 5))
    unipotent = shear(shear_amplitude)
    assert congruence(unipotent, SPIN_ZERO) == SPIN_ZERO
    spectator_seed = (Gaussian(Q(1)), Gaussian(Q(2), Q(1, 2)), ZERO, Gaussian(Q(3)))
    product_seed = spectator_seed + (ZERO,) * 4
    moved_seed = tuple(
        sum((unipotent[i // 4][spin] * product_seed[4 * spin + i % 4]
             for spin in range(2)), ZERO)
        for i in range(8)
    )
    assert moved_seed == product_seed

    for ratio in map(Q, (1, 2, 10, 100)):
        marginal = diagonal_witness(ratio)
        form = clock(marginal)
        assert form == hermitian(1 / ratio, ZERO, ratio)
        assert determinant(form) == ONE
        assert form[1][1].real / form[0][0].real == ratio**2
        assert trace(multiply(form, marginal)) == 2 * ratio / (1 + ratio**2)
        assert probability(marginal, form, SPIN_ZERO) == Q(1, 2)
        transformed_form = congruence(adjoint(unipotent), form)
        assert transformed_form[0][1] == shear_amplitude.scale(1 / ratio)
        assert transformed_form != form
    print("The pure spin product is fixed by the shear. The tested positive clocks are moved.")
    print("The approaching clocks have condition numbers 1, 4, 100 and 10000.")


def verify_non_affinity():
    # Each block gives the four spectator probabilities for one spin label.
    first = ((Q(4, 5), Q(0), Q(0), Q(0)), (Q(0), Q(1, 5), Q(0), Q(0)))
    second = ((Q(0), Q(1, 5), Q(0), Q(0)), (Q(4, 5), Q(0), Q(0), Q(0)))
    mixture = tuple(tuple((a + b) / 2 for a, b in zip(left, right))
                    for left, right in zip(first, second))

    def readout(state):
        marginal = hermitian(sum(state[0]), ZERO, sum(state[1]))
        form = clock(marginal)
        denominator = trace(multiply(form, marginal))
        return sum(form[spin][spin].real * state[spin][0] for spin in range(2)) / denominator

    assert readout(first) == readout(second) == Q(1, 2)
    assert readout(mixture) == Q(4, 5)
    print("Spectator outcome zero has weight 1/2 in each input and 4/5 in their equal mixture.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact replay with assertions enabled.")
    verify_readouts()
    verify_boundary()
    verify_non_affinity()
