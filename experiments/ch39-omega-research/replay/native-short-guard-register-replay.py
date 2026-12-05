"""Exact certificates for native short tangent probes and six-prime guards."""

from itertools import combinations, product
from math import prod


PRIMES = (2, 3, 5, 7, 11, 13)
TOKEN = 17
TRIGRAMS = tuple(product((1, -1), repeat=3))
PATTERNS = ((),) + tuple(combinations(range(8), 1)) + tuple(combinations(range(8), 2))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross(left, right):
    a, b, c = left
    x, y, z = right
    return (b * z - c * y, c * x - a * z, a * y - b * x)


def gate_address(right):
    left = (right[2], right[0], right[1])
    return prod(prime for prime, sign in zip(PRIMES, left + right) if sign == 1)


def displacement(axis, derivative):
    height = dot(axis, derivative)
    numerators = [
        sign * height + wedge - 3 * value
        for sign, wedge, value in zip(axis, cross(axis, derivative), derivative)
    ]
    assert all(value % 2 == 0 for value in numerators)
    return tuple(value // 2 for value in numerators)


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def check_geometry():
    addresses = tuple(map(gate_address, TRIGRAMS))
    assert addresses == (30030, 1155, 546, 21, 1430, 55, 26, 1)
    # Return the coefficients of the three inner products in S^{-1},
    # where beta is the reciprocal of the inverse Gauss metric ratio.
    expected = (
        ((-1, 0, 1), ((0, -2), (-4, 2), (-4, 4)), 2),
        ((-3, 1, 2), ((92, 10), (-228, 44), (-320, 34)), 4),
    )
    for derivative, pairings, minimum in expected:
        all_vectors = tuple(displacement(signs, derivative) for signs in TRIGRAMS)
        selected = tuple(all_vectors[index] for index in (0, 1, 2, 4))
        vectors = all_vectors if derivative == (-3, 1, 2) else selected
        assert min(abs(dot(a, cross(b, c))) for a, b, c in combinations(vectors, 3)) == minimum
        if derivative == (-3, 1, 2):
            affine_minors = [
                abs(dot(difference(b, a), cross(difference(c, a), difference(d, a))))
                for a, b, c, d in combinations(all_vectors, 4)
            ]
            assert len(affine_minors) == 70 and min(affine_minors) == 4
        a, b, c, d = selected
        pairs = ((cross(a, b), cross(c, d)),
                 (cross(a, c), cross(b, d)),
                 (cross(a, d), cross(b, c)))
        result = []
        for left, right in pairs:
            beta_term = sum(left) * sum(right)
            assert beta_term % 3 == 0
            beta_term //= 3
            result.append((dot(left, right) - beta_term, beta_term))
        assert tuple(result) == pairings
    return addresses


def six_prime_code(rank):
    return prod(p for bit, p in enumerate(PRIMES) if (rank >> bit) & 1)


def trace(program, initial):
    states = [initial]
    while len(states) <= 3:
        current = states[-1]
        for numerator, denominator in program:
            if current % denominator == 0:
                states.append(numerator * (current // denominator))
                break
        else:
            return states
    raise AssertionError(f"Unexpected additional transition from {initial}")


def check_program(addresses):
    table = {six_prime_code(rank): pattern for rank, pattern in enumerate(PATTERNS)}
    assert len(table) == 37 and table[1] == ()
    previous_input_exponent = 0
    blocks = []
    tests = []
    for gate, address in enumerate(addresses):
        output_exponent = previous_input_exponent + 1
        input_exponent = 2 * previous_input_exponent + 3
        admission_divisor = TOKEN ** (input_exponent - output_exponent)
        rejection_divisor = TOKEN ** input_exponent
        output_token = TOKEN ** output_exponent
        block = [
            (1, (admission_divisor if gate in table[code] else rejection_divisor) * code)
            for code in sorted(table, reverse=True)
        ]
        block.append((address, output_token))
        blocks.append(block)
        for code, pattern in table.items():
            initial = rejection_divisor * code
            expected = [initial, output_token, address] if gate in pattern else [initial, 1]
            tests.append((initial, expected))
        previous_input_exponent = input_exponent
    program = [fraction for block in reversed(blocks) for fraction in block]
    assert len(program) == 304 and len(tests) == 296
    for initial, expected in tests:
        assert trace(program, initial) == expected
    return len(tests)


if __name__ == "__main__":
    addresses = check_geometry()
    print(
        "Verified eight native addresses, tangent determinants, 70 affine minors, "
        f"and {check_program(addresses)} traces of one FRACTRAN program."
    )
