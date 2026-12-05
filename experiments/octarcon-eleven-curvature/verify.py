"""Replay the finite group arithmetic in the curvature theorem at odd part eleven."""

from itertools import combinations, permutations

BITS = 11
ALL = (1 << BITS) - 1
ORDINARY = [(2046, 1026), (2046, 96), (2046, 144)]
EXCEPTIONAL = [(15, 3), (63, 12)]


def shift(word, amount):
    return ((word << amount) | (word >> (BITS - amount))) & ALL


def field_reduce(polynomial):
    while polynomial.bit_length() >= BITS:
        polynomial ^= ALL << (polynomial.bit_length() - BITS)
    return polynomial


def field_multiply(left, right):
    product = 0
    while right:
        if right & 1:
            product ^= left
        right >>= 1
        left <<= 1
    return field_reduce(product)


def field_power(base, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = field_multiply(result, base)
        base = field_multiply(base, base)
        exponent >>= 1
    return result


def determinant(matrix):
    size = len(matrix)
    result = 0
    for permutation in permutations(range(size)):
        term = 1
        for row, column in enumerate(permutation):
            term = field_multiply(term, matrix[row][column])
        result ^= term
    return result


def check_reflections(signs, translation):
    assert signs and signs.bit_count() % 2 == 0
    assert (translation & ~signs) == 0
    for coordinate in range(BITS):
        sign = 1
        displacement = 0
        for generator in range(BITS):
            bit = 1 << coordinate
            if shift(translation, generator) & bit:
                displacement += sign
            if shift(signs, generator) & bit:
                sign = -sign
        assert (sign, displacement) == (1, 0)


def commutator(block, first, second):
    """Coordinates of the integral translation [s_first,s_second] divided by two."""
    signs, translation = block
    a, b = shift(signs, first), shift(translation, first)
    c, d = shift(signs, second), shift(translation, second)
    return [
        ((b >> k) & (c >> k) & 1) - ((d >> k) & (a >> k) & 1)
        for k in range(BITS)
    ]


def pack_parities(coordinates):
    return sum((value % 2) << index for index, value in enumerate(coordinates))


def field_and_parity_rows(block):
    words = [pack_parities(commutator(block, 0, j)) for j in range(1, 6)]
    return [field_reduce(v) for v in words], [v.bit_count() % 2 for v in words]


def add_rows(left, right):
    """Add two translations modulo twice the even-sum lattice, and their central traces."""
    v, w, p, q, h = left
    other_v, other_w, other_p, other_q, other_h = right
    return (v ^ other_v, w ^ other_w,
            p ^ other_p ^ ((v & other_v).bit_count() % 2),
            q ^ other_q ^ ((w & other_w).bit_count() % 2), h ^ other_h)


def pivot(row):
    v, w, p, q, h = row
    return ((v << 23) | (w << 12) | (p << 11) | (q << 10) | h).bit_length()


def subgroup_exponent(generators):
    """Binary elimination in the abelian translation subgroup, including square carries."""
    basis = {}
    pending = list(generators)
    while pending:
        row = pending.pop()
        while (key := pivot(row)) != 0:
            if key not in basis:
                basis[key] = row
                pending.append(add_rows(row, row))
                break
            row = add_rows(row, basis[key])
    return len(basis)


def exceptional_order():
    rows = [(0, 0, 0, 0, 1)]  # Normalize the common peripheral square to one in F32.
    for i, j in combinations(range(BITS), 2):
        u, v = [commutator(block, i, j) for block in EXCEPTIONAL]
        word_u, word_v = pack_parities(u), pack_parities(v)
        alpha = field_power(2, (i - j) % BITS)
        trace = alpha ^ field_power(alpha, 32)
        rows.append((word_u, word_v, sum(x // 2 for x in u) % 2,
                     sum(x // 2 for x in v) % 2, trace))
        for k in range(BITS):
            witnesses = [(word & shift(signs, k)).bit_count() % 2
                         for word, (signs, _) in zip((word_u, word_v), EXCEPTIONAL)]
            rows.append((0, 0, *witnesses, 0))
    return subgroup_exponent(rows)


def main():
    for block in ORDINARY + EXCEPTIONAL:
        check_reflections(*block)
    ordinary = [field_and_parity_rows(block) for block in ORDINARY]
    assert all(not any(parities) for _, parities in ordinary)
    rows = [fields for fields, _ in ordinary]
    minors = [determinant([[row[c] for c in columns] for row in rows[:len(columns)]])
              for columns in ((0,), (0, 1), (0, 1, 3))]
    assert minors == [1019, 544, 36]
    first, second = [field_and_parity_rows(block) for block in EXCEPTIONAL]
    assert first == ([4, 12, 8, 0, 0], [1, 0, 1, 0, 0])
    assert second == ([field_multiply(5, item) for item in first[0]], [0] * 5)
    triples = [tuple((pack_parities(commutator(block, 0, 1)) & shift(block[0], k))
                     .bit_count() % 2 for block in EXCEPTIONAL) for k in (0, 3)]
    assert triples == [(1, 0), (0, 1)]
    # The common sign image has dimension ten. The central product adds two further bits.
    excess = exceptional_order()
    assert excess == 17
    assert 10 + excess + 2 == 29
    intervals = [(10 + 10*r, 10 + 10*r + r + 7) for r in (1, 2, 3)]
    assert intervals == [(20, 28), (30, 39), (40, 50)]
    assert intervals[-1][1] + 1 == intervals[-1][0] + 11
    print("ordinary minors:", minors)
    print("exceptional triple parities:", triples)
    print("exceptional exponents: translations", excess, "joined group", 10 + excess,
          "central product", 10 + excess + 2)
    print("ordinary intervals:", intervals, "with the final interval repeating every eleven")


if __name__ == "__main__":
    main()
