"""Exact two-axis midpoint test for a channel and a conditional spin filter."""
from fractions import Fraction as Q

I = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
AXES = {"X": X, "Z": Z}
BETA = Q(4, 5)
CENTER = ((Q(1, 2), 0), (0, Q(1, 2)))


def scale(factor, matrix):
    return tuple(tuple(factor * value for value in row) for row in matrix)


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(row_l, row_r))
                 for row_l, row_r in zip(left, right))


def mul(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col))
                       for col in zip(*right)) for row in left)


def congruence(operator, rho):
    return mul(mul(operator, rho), tuple(zip(*operator)))


def trace(matrix):
    return matrix[0][0] + matrix[1][1]


def channel(kraus, rho):
    output = ((0, 0), (0, 0))
    for operator in kraus:
        output = add(output, congruence(operator, rho))
    return output


def filtered(axis, sign, rho):
    operator = scale(Q(1, 3), add(scale(2, I), scale(sign, axis)))
    unnormalized = congruence(operator, rho)
    accepted = trace(unnormalized)
    assert 0 < accepted <= 1
    return scale(1 / accepted, unnormalized), accepted


def fixture(name, kraus, expected_defect):
    assert channel(tuple(tuple(zip(*k)) for k in kraus), I) == I
    center_output = channel(kraus, CENTER)
    defects, acceptance, errors, slopes, offsets = [], [], [], [], []
    for axis in AXES.values():
        eigen_expectations = []
        for sign in (-1, 1):
            eigenstate = scale(Q(1, 2), add(I, scale(sign, axis)))
            output = trace(mul(axis, channel(kraus, eigenstate)))
            eigen_expectations.append(output)
            errors.append((1 - sign * output) / 2)
        slope = (eigen_expectations[1] - eigen_expectations[0]) / 2
        offset = trace(mul(axis, center_output))
        slopes.append(slope)
        offsets.append(offset)
        assert offset == sum(eigen_expectations) / 2
        assert abs(slope) + abs(offset) <= 1

        for sign in (-1, 1):
            before, accepted_before = filtered(axis, sign, CENTER)
            after, accepted_after = filtered(axis, sign, center_output)
            diff = trace(mul(axis, add(channel(kraus, before), scale(-1, after))))
            predicted = sign * BETA * (slope - (1 - offset**2) / (1 + sign * BETA * offset))
            assert diff == predicted
            assert accepted_before == Q(5, 9)
            assert accepted_after == (5 + 4 * sign * offset) / 9
            acceptance.append(accepted_after)
            defects.append(abs(diff) / BETA)

    for slope in slopes:
        assert slope**2 + sum(offset**2 for offset in offsets) <= 1
    defect = max(defects)
    assert defect == expected_defect
    if defect <= Q(1, 4):
        assert all(slope >= 1 - defect for slope in slopes)
        assert all(abs(offset) <= defect for offset in offsets)
        assert max(errors) <= defect
    print(f"{name:16s} defect={str(defect):>12s}  wrong={str(max(errors)):>10s}"
          f"  min accept={min(acceptance)}")


def spin_marginal(joint):
    return tuple(tuple(sum(joint[2 * i + k][2 * j + k] for k in range(2))
                       for j in range(2)) for i in range(2))


def spectator_correlation_control():
    bell = scale(Q(1, 2), ((1, 0, 0, 1), (0, 0, 0, 0),
                          (0, 0, 0, 0), (1, 0, 0, 1)))
    swap = ((1, 0, 0, 0), (0, 0, 1, 0), (0, 1, 0, 0), (0, 0, 0, 1))

    def with_spectator(spin):
        return tuple(tuple(spin[i // 2][j // 2] * I[i % 2][j % 2]
                           for j in range(4)) for i in range(4))

    swapped = congruence(swap, bell)
    assert spin_marginal(bell) == spin_marginal(swapped) == CENTER
    for axis in AXES.values():
        for sign in (-1, 1):
            operator = scale(Q(1, 3), add(scale(2, I), scale(sign, axis)))
            filter_first = congruence(swap, congruence(with_spectator(operator), bell))
            filter_last = congruence(with_spectator(operator), swapped)
            for joint in (filter_first, filter_last):
                accepted = sum(joint[i][i] for i in range(4))
                assert accepted == Q(5, 9)
                expectation = trace(mul(axis, spin_marginal(joint))) / accepted
                assert expectation == sign * BETA

            eigenstate = scale(Q(1, 2), add(I, scale(sign, axis)))
            product = scale(Q(1, 2), with_spectator(eigenstate))
            outcome = spin_marginal(congruence(swap, product))
            assert outcome == CENTER
            error = (1 - sign * trace(mul(axis, outcome))) / 2
            assert error == Q(1, 2)
    print("Bell + SWAP      defect=           0  product-reference wrong=1/2  accept=5/9")


def main():
    fixture("identity", (I,), Q(0))
    fixture("phase flip", (Z,), Q(2))
    fixture("Z pinching", (((1, 0), (0, 0)), ((0, 0), (0, 1))), Q(1))
    fixture("Z reset", (((1, 0), (0, 0)), ((0, 1), (0, 0))), Q(1))
    fixture("rotation", (scale(Q(1, 101), ((99, -20), (20, 99))),), Q(800, 10201))
    amplitude = (
        ((1, 0), (0, Q(99, 101))),
        ((0, Q(20, 101)), (0, 0)),
    )
    gamma = Q(400, 10201)
    fixture("damping", amplitude, (1 - gamma**2) / (1 - BETA * gamma) - (1 - gamma))


if __name__ == "__main__":
    main()
    spectator_correlation_control()
