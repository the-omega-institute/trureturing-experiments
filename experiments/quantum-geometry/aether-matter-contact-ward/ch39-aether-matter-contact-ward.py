from fractions import Fraction as Q


def block_matrix(upper_left, upper_right, lower_left, lower_right):
    return tuple(
        left + right
        for lhs, rhs in ((upper_left, upper_right), (lower_left, lower_right))
        for left, right in zip(lhs, rhs)
    )


def multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in columns) for row in left)


def difference(left, right):
    return tuple(tuple(a - b for a, b in zip(row_a, row_b)) for row_a, row_b in zip(left, right))


def commutator(left, right):
    return difference(multiply(left, right), multiply(right, left))


def inverse_block(matrix):
    (a, b), (c, d) = matrix
    determinant = a * d - b * c
    assert a > 0 and b == c and determinant > 0
    return ((d / determinant, -b / determinant), (-c / determinant, a / determinant))


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def main():
    zero = ((0, 0), (0, 0))
    identity = ((1, 0), (0, 1))
    negative_identity = ((-1, 0), (0, -1))
    generator = block_matrix(zero, identity, negative_identity, zero)

    gradient = ((Q(1, 4), 0), (0, Q(3, 4)))
    radial = ((Q(5, 2), Q(3, 2)), (Q(3, 2), Q(5, 2)))
    mass = difference(radial, ((Q(13, 64), 0), (0, Q(39, 64))))
    assert commutator(gradient, mass) != zero
    operator = block_matrix(mass, zero, zero, radial)
    inverse = block_matrix(inverse_block(mass), zero, zero, inverse_block(radial))
    ward_insertion = commutator(generator, operator)
    assert trace(multiply(inverse, ward_insertion)) == 0
    inverse_ward_inverse = multiply(multiply(inverse, ward_insertion), inverse)

    def mixed_terms(source):
        pair = -trace(multiply(inverse_ward_inverse, source)) / 2
        contact = trace(multiply(inverse, commutator(generator, source))) / 2
        return pair, contact

    for i in range(4):
        for j in range(i, 4):
            symmetric_source = tuple(
                tuple(int((r, c) in {(i, j), (j, i)}) for c in range(4)) for r in range(4)
            )
            pair, contact = mixed_terms(symmetric_source)
            assert pair + contact == 0

    pair, contact = mixed_terms(ward_insertion)
    assert pair < 0 and contact > 0
    assert pair + contact == 0
    print("Ward mixed derivative cancellation holds on the ten symmetric source directions.")
    print("Pure conjugation gives pair and contact terms", pair, contact)


if __name__ == "__main__":
    main()
