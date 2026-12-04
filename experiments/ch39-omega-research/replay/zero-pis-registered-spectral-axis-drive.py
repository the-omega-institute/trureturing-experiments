"""Check the four-pulse endpoints using left-action matrices over Z[sqrt(2)]."""

from itertools import product


def left_matrix(q):
    a, b, c, d = q
    return ((a, -b, -c, -d), (b, a, -d, c),
            (c, d, a, -b), (d, -c, b, a))


def times(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, column))
                       for column in zip(*b)) for row in a)


def word_product(word):
    # Each pair stores the rational and sqrt(2) coefficients of one numerator.
    rational, radical = left_matrix((1, 0, 0, 0)), left_matrix((0, 0, 0, 0))
    for a, b in word:
        aa, ab = times(rational, a), times(rational, b)
        ba, bb = times(radical, a), times(radical, b)
        rational = tuple(tuple(x + 2 * y for x, y in zip(r, s)) for r, s in zip(aa, bb))
        radical = tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(ab, ba))
    return rational, radical


def matrix_word(mark):
    def factor(a, b):
        return left_matrix(a), left_matrix(b)

    # Tangents of the j, k, j, i angles are 1-sqrt(2), sqrt(2),
    # -1-sqrt(2), and 1. All four cosines have positive sign.
    return (factor((1, 0, mark, 0), (0, 0, -mark, 0)),
            factor((1, 0, 0, 0), (0, 0, 0, mark)),
            factor((1, 0, -mark, 0), (0, 0, -mark, 0)),
            factor((1, mark, 0, 0), (0, 0, 0, 0)))


def check_steering():
    i, j, k = (left_matrix(q) for q in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)))
    unit = left_matrix((1, 1, 1, 1))  # Twice the unit cycling i -> j -> k -> i.
    assert times(unit, i) == times(j, unit)
    assert times(unit, j) == times(k, unit)
    assert times(j, i) == times(left_matrix((0, -1, 0, 0)), j)


def main():
    zero = left_matrix((0, 0, 0, 0))
    # Product of squared numerator norms: (4-2s)*3*(4+2s)*2 = 48.
    assert (16 - 8) * 3 * 2 == 48
    for mark, inverse in product((-1, 1), (False, True)):
        word = matrix_word(mark)
        if inverse:
            word = tuple((tuple(zip(*a)), tuple(zip(*b))) for a, b in reversed(word))
        a, b, c, d = -mark, 1, 1 - mark, 1 + mark
        if inverse:
            b, c, d = -b, -c, -d
        expected = left_matrix((2 * a, 2 * b, 2 * c, 2 * d))
        assert word_product(word) == (zero, expected)
        print(f"mark={mark:+d} inverse={inverse} numerator=2*sqrt(2)*{(a, b, c, d)}")
    check_steering()
    print("Both signed endpoint matrices, both inverses and fixed axis rotations agree exactly.")


if __name__ == "__main__":
    main()
