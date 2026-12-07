"""Exact invariant-source transfer under two separated gauge choices."""

from fractions import Fraction


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def solve(matrix, right):
    rows = [[Fraction(value) for value in (*row, entry)] for row, entry in zip(matrix, right)]
    for j in range(len(rows)):
        pivot = rows[j][j]
        assert pivot
        rows[j] = [value / pivot for value in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [value - row[j] * pivot_value
                           for value, pivot_value in zip(row, rows[j])]
    return tuple(row[-1] for row in rows)


def check_gauge_responses():
    source = (Fraction(4, 7), Fraction(-2, 3), Fraction(0))
    test = (Fraction(5, 9), Fraction(1, 2), Fraction(0))
    slow = Fraction(3, 5)
    first = (Fraction(2, 3), Fraction(3, 4), (1, -2), (2, 3))
    second = (Fraction(4, 5), Fraction(7, 8), (-1, 3), (1, -2))
    for speed in (Fraction(0), Fraction(5, 7), Fraction(2)):
        stiffness = (slow**2 - speed**2, 1 - speed**2, Fraction(0))
        invariant_responses = []
        gauge_parts = []
        for tilde, hat, readout, addition in (first, second):
            assert slow < tilde < hat < 1
            alpha, beta = (c**2 - speed**2 for c in (tilde, hat))
            observation = (*readout, alpha)
            modification = (*addition, beta)
            fixed = tuple(tuple((stiffness[i] if i == j else 0)
                                + modification[i] * observation[j] for j in range(3))
                          for i in range(3))

            # The gauge image is the third coordinate, and both sources kill it.
            assert fixed[2] == tuple(beta * value for value in observation)
            field = solve(fixed, source)
            dual_field = solve(fixed, test)
            assert dot(observation, field) == 0
            assert tuple(a * b for a, b in zip(stiffness, field)) == source
            assert dot(test, field) == dot(source, dual_field)
            invariant_responses.append(dot(test, field))
            gauge_parts.append(field[2])
        assert invariant_responses[0] == invariant_responses[1]
        assert gauge_parts[0] != gauge_parts[1]


def check_relational_labels():
    jacobian = ((2, 1, 0, 0), (0, 1, 1, 0), (0, 0, 3, 1), (0, 0, 0, 2))
    scalar_gradient = (Fraction(1, 3), 2, -1, Fraction(4, 5))
    gauge_shift = (Fraction(4, 7), -1, Fraction(3, 2), 1)
    label_variation = (Fraction(1, 3), Fraction(2, 5), 0, Fraction(1, 2))
    scalar_variation = Fraction(-3, 8)
    label_motion = tuple(dot(row, gauge_shift) for row in jacobian)

    pure_gauge = dot(scalar_gradient, gauge_shift) - dot(
        scalar_gradient, solve(jacobian, label_motion))
    assert pure_gauge == 0

    original_readout = scalar_variation - dot(
        scalar_gradient, solve(jacobian, label_variation))
    mixed_labels = tuple(a + b for a, b in zip(label_variation, label_motion))
    moved_readout = scalar_variation + dot(scalar_gradient, gauge_shift) - dot(
        scalar_gradient, solve(jacobian, mixed_labels))
    assert original_readout != 0 and moved_readout == original_readout


if __name__ == "__main__":
    check_gauge_responses()
    check_relational_labels()
    print("Exact invariant responses, adjoint pairing and relational gauge cancellation verified.")
