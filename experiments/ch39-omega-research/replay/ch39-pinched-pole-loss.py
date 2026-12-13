"""Exact graded-Gram replay for a fixed heralded qubit filter."""

from collections import Counter
from fractions import Fraction as F


def filter_entries(correct, wrong, scale_squared=F(1)):
    """Return (t power, polynomial in retention) for B00, B01, B11."""
    assert correct.keys().isdisjoint(wrong)
    for row in (correct, wrong):
        assert scale_squared * sum(value**2 for value in row.values()) <= 1

    entries = []
    for left, right in ((correct, correct), (correct, wrong), (wrong, wrong)):
        left_weight, = {word.bit_count() for word in left}
        right_weight, = {word.bit_count() for word in right}
        coefficients = Counter()
        for word, a in left.items():
            for other, b in right.items():
                distance = (word ^ other).bit_count()
                coefficients[distance] += scale_squared * a * b
        entries.append((left_weight + right_weight, dict(coefficients)))
    return entries


def check_at_half(entries, copies, expected):
    half = F(1, 2)
    (a_order, a), (b_order, b), (c_order, c) = [
        (order, sum(coefficient * half**power for power, coefficient in poly.items()))
        for order, poly in entries
    ]
    assert a > 0 and b_order == a_order + 1 and c_order == a_order + 2

    # Tr(B) supplies the conditional denominator. The physical success
    # denominator is (1+t^2)^copies, with quadratic coefficient -copies
    # in its reciprocal.
    coherence, loss = b / a, c / a
    determinant = a * c - b**2
    assert determinant > 0
    actual = (
        coherence, loss, (2 * b_order, determinant), determinant / a**2,
        (a_order, a, c - copies * a),
    )
    assert actual == expected, (actual, expected)


def check_middle_block(singletons, pairs):
    def gram(left, right):
        return [[F(1, 2)**((word ^ other).bit_count()) for other in right] for word in left]

    # Pairs are ordered by complements. A=D and C are each constant on
    # the diagonal and off it, so both preserve the same two eigenspaces.
    diagonal = gram(singletons, singletons)
    cross = gram(singletons, pairs)
    assert diagonal == gram(pairs, pairs)
    for matrix, own, other in ((diagonal, F(1), F(1, 4)), (cross, F(1, 8), F(1, 2))):
        assert matrix == [[own if i == j else other for j in range(3)] for i in range(3)]
    symmetric = sum(cross[0]) / sum(diagonal[0])
    orthogonal = (cross[0][0] - cross[0][1]) / (diagonal[0][0] - diagonal[0][1])
    assert (symmetric, orthogonal) == (F(3, 4), F(-1, 2))
    assert F(1, 4) / max(abs(symmetric), abs(orthogonal))**2 == F(4, 9)


def main():
    for copies in range(1, 9):
        correct = {0: F(1)}
        wrong = {1 << i: F(1, copies) for i in range(copies)}
        entries = filter_entries(correct, wrong)
        expected_loss = {0: F(1, copies)}
        if copies > 1:
            expected_loss[2] = 1 - F(1, copies)
        assert entries == [(0, {0: F(1)}), (1, {1: F(1)}), (2, expected_loss)]
        if copies == 3:
            check_at_half(entries, copies, (F(1, 2), F(1, 2), (2, F(1, 4)),
                                           F(1, 4), (0, F(1), F(-5, 2))))

    singletons = [0b001, 0b010, 0b100]
    pairs = [0b111 ^ word for word in singletons]
    correct = dict.fromkeys(singletons, F(1))
    wrong = dict.fromkeys(pairs, F(2, 3))
    entries = filter_entries(correct, wrong, F(1, 3))
    assert entries == [(2, {0: F(1), 2: F(2)}), (3, {1: F(4, 3), 3: F(2, 3)}),
                       (4, {0: F(4, 9), 2: F(8, 9)})]
    check_at_half(entries, 3, (F(1, 2), F(4, 9), (6, F(7, 16)),
                              F(7, 36), (2, F(3, 2), F(-23, 6))))
    check_middle_block(singletons, pairs)
    assert F(1, 2) - F(4, 9) == F(1, 18)

    print("Positive pole: k=1..8, exact retention coefficients, contractive filter")
    print("k=3, lambda=1/2: coherence slope 1/2 in both cases")
    print("Positive pole: q=1/2, det B=t^2/4, success=1-5*t^2/2+O(t^4)")
    print("Vanishing pole: q=4/9, det B=7*t^6/16, success=3*t^2/2-23*t^4/6+O(t^6)")
    print("Vanishing pole: conditional determinant coefficient 7/36, whitened modes 3/4 and -1/2")


if __name__ == "__main__":
    main()
