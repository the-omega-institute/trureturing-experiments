"""Exact replay of the quantum side-register separation."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

IDENTITY = ((Q(1), Q(0)), (Q(0), Q(1)))


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def difference(left, right):
    return tuple(tuple(x - y for x, y in zip(row, other)) for row, other in zip(left, right))


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def positive_semidefinite(matrix):
    assert matrix[0][1] == matrix[1][0]
    return matrix[0][0] >= 0 and matrix[1][1] >= 0 and determinant(matrix) >= 0


def trace_product(left, right):
    return sum(left[i][j] * right[j][i] for i in (0, 1) for j in (0, 1))


def verify():
    states = (scale(Q(1, 5), ((4, 1), (1, 1))), scale(Q(1, 5), ((4, -1), (-1, 1))))
    assert all(positive_semidefinite(state) and determinant(state) > 0 for state in states)
    projectors = (
        scale(Q(1, 5), ((1, -2), (-2, 4))),
        scale(Q(1, 5), ((1, 2), (2, 4))),
    )
    for projector in projectors:
        assert positive_semidefinite(projector)
        assert determinant(projector) == 0 and trace_product(IDENTITY, projector) == 1
        assert positive_semidefinite(difference(IDENTITY, projector))

    for spin in (0, 1):
        slack = difference(scale(3, states[spin]), states[1 - spin])
        assert positive_semidefinite(slack)
        assert determinant(slack) == 0 and trace_product(IDENTITY, slack) > 0
        assert trace_product(slack, projectors[spin]) == 0
    assert trace_product(*projectors) == Q(9, 25)

    # For distinct rank-one support rays, the accept-both effect is zero.
    # Positivity of the remaining effect is then exactly the middle inequality.
    remainder = difference(difference(IDENTITY, projectors[0]), projectors[1])
    projector_sum = difference(IDENTITY, remainder)
    assert projector_sum == ((Q(2, 5), 0), (0, Q(8, 5)))
    compatible_scale = 1 / projector_sum[1][1]
    assert compatible_scale == Q(5, 8)
    parent_remainder = difference(IDENTITY, scale(compatible_scale, projector_sum))
    assert parent_remainder == ((Q(3, 4), 0), (0, 0))
    assert positive_semidefinite(parent_remainder)
    assert not positive_semidefinite(remainder)

    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    for name, factor, expected in (
        ("joint", Q(1), Q(6, 25)),
        ("fixed POVM first", compatible_scale, Q(3, 20)),
    ):
        effects = tuple(scale(factor, projector) for projector in projectors)
        probabilities = tuple(
            tuple(trace_product(state, effect) for effect in effects) for state in states
        )
        assert probabilities == (
            (factor * Q(4, 25), factor * Q(12, 25)),
            (factor * Q(12, 25), factor * Q(4, 25)),
        )
        for label in labels:
            row = walsh["pinched_walsh_row"](label, Q(1, 2))
            output = tuple(
                mass * probabilities[label[0]][measured_spin]
                for (measured_spin, _), mass in zip(labels, row)
            )
            success = sum(output)
            assert success == expected
            assert tuple(mass / success for mass in output) == walsh["whiten"](row)
        print(f"{name}: exact whitening, success {expected} on all eight labels")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    verify()
