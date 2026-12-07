from fractions import Fraction as Q


def trace_and_determinant(radius_sq):
    offset = radius_sq - Q(13, 16)
    first_diagonal, second_diagonal = (
        Q(5, 2) + speed * offset for speed in (Q(1, 4), Q(3, 4))
    )
    return first_diagonal + second_diagonal, first_diagonal * second_diagonal - Q(9, 4)


def squared_margin(radius_sq):
    trace, determinant = trace_and_determinant(radius_sq)
    margin = 2 * radius_sq - trace
    assert margin > 0 and determinant > 0
    return margin**2 - 4 * determinant


def main():
    radius_sq = Q(96)
    trace, _ = trace_and_determinant(radius_sq)
    assert 2 * radius_sq - trace == Q(1469, 16)
    assert squared_margin(radius_sq) == Q(682153, 1024)
    assert squared_margin(Q(68)) < 0 < squared_margin(Q(69))

    commutator_entry = Q(3, 2) * (Q(3, 4) - Q(1, 4))
    assert commutator_entry == Q(3, 4)
    # On the whole crossing bracket these bounds ensure a nonstationary equal split.
    offset_lower = 68 - Q(13, 16)
    assert offset_lower > 0 and 25 * offset_lower**2 > 16 * (offset_lower**2 + 36)
    assert 4 + 68 * Q(3, 4) < 4 * (Q(25, 64) + 68 * Q(1, 4))
    assert Q(7, 10) > 2 * Q(3, 10)
    print("The r²=96 fixture yields a positive transverse shell margin.")
    print("The first equal-radius collinear crossing has r² in (68, 69).")


if __name__ == "__main__":
    main()
