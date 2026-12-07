from fractions import Fraction as Q
from itertools import permutations


def determinant(matrix):
    size = len(matrix)
    result = Q(0)
    for order in permutations(range(size)):
        inversions = sum(order[i] > order[j] for i in range(size) for j in range(i + 1, size))
        term = Q((-1) ** inversions)
        for row, column in enumerate(order):
            term *= matrix[row][column]
        result += term
    return result


def unreduced_kinetic(momentum, planck_sq, c13, c2, delta, clock, rods, mixing, expansion):
    # Coordinates are zeta-dot, rod-dot, clock-dot, lapse, shift.
    trace = (3, 0, 0, 0, -momentum)
    clock_residual = (0, 0, 1, -1, 0)
    terms = (
        (2 * planck_sq * (1 - c13), (1, 0, 0, 0, 0)),
        (planck_sq * (1 - c13), (1, 0, 0, 0, -momentum)),
        (expansion - planck_sq * (1 + c2), trace),
        (planck_sq * delta * momentum**2, (0, 0, 0, 1, 0)),
        (clock, clock_residual),
        (rods, (0, 1, 0, 0, -1)),
    )
    return [
        [
            sum(weight * vector[i] * vector[j] for weight, vector in terms)
            + mixing * (trace[i] * clock_residual[j] + clock_residual[i] * trace[j])
            for j in range(5)
        ]
        for i in range(5)
    ]


def main():
    planck_sq, clock, rods, mixing = Q(2), Q(2), Q(3), Q(1)
    c13, c2, delta = Q(-1, 4), Q(-2), Q(1, 2)
    for expansion, expected_D in ((Q(-7, 2), Q(7, 8)), (Q(-7, 3), Q(0)), (Q(1, 2), Q(-17, 8))):
        effective_c2 = c2 + (mixing**2 / clock - expansion) / planck_sq
        effective_D = 1 + (c13 + 3 * effective_c2) / 2
        assert effective_D == expected_D
        for momentum in (Q(1, 64), Q(1, 2), Q(3)):
            kinetic = unreduced_kinetic(
                momentum, planck_sq, c13, c2, delta, clock, rods, mixing, expansion
            )
            auxiliary = [row[-2:] for row in kinetic[-2:]]
            auxiliary_determinant = determinant(auxiliary)
            assert auxiliary[0][0] > 0 and auxiliary_determinant > 0
            exact_factor = (
                -4 * (1 - c13) * effective_D * planck_sq**3 * delta * momentum**4 * clock * rods
            )
            assert determinant(kinetic) == exact_factor
            if effective_D < 0:
                assert all(determinant([row[:n] for row in kinetic[:n]]) > 0 for n in range(1, 6))
        print(f"Effective homogeneous D={effective_D}: exact augmented and constrained determinant signs agree.")


if __name__ == "__main__":
    main()
