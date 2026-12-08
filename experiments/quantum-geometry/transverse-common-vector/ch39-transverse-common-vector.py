"""Exact occupation-basis checks of the pair-creation lower bound."""

from fractions import Fraction as Q
from math import factorial, prod


def norm_squared(state):
    return sum(value**2 * prod(factorial(m) for m in occupation)
               for occupation, value in state.items())


def inner(first, second):
    return sum(
        value * second.get(occupation, 0) * prod(factorial(m) for m in occupation)
        for occupation, value in first.items()
    )


def apply_word(state, indices, creation):
    result = state
    for index, create in zip(indices, creation):
        next_state = {}
        for occupation, coefficient in result.items():
            data = list(occupation)
            if create:
                data[index] += 1
            else:
                coefficient *= data[index]
                data[index] -= 1
            if coefficient:
                key = tuple(data)
                next_state[key] = next_state.get(key, 0) + coefficient
        result = next_state
    return result


def apply_quadratic(state, matrix, creation):
    out = {}
    for i, row in enumerate(matrix):
        for j, coefficient in enumerate(row):
            if coefficient:
                for index, value in apply_word(state, (j, i), creation).items():
                    out[index] = out.get(index, 0) + coefficient * value
    return out


def verify_squeezed_form():
    p, q, frequency = Q(5, 4), Q(3, 4), Q(2)
    assert p**2 - q**2 == 1
    state = {(0,): Q(3, 7), (1,): Q(-2, 5), (2,): Q(1, 6)}
    negative = apply_word(state, (0,), (False,))
    positive = apply_word(state, (0,), (True,))
    output = {
        key: p * negative.get(key, 0) + q * positive.get(key, 0)
        for key in negative.keys() | positive.keys()
    }
    number = sum(n * value**2 * factorial(n) for (n,), value in state.items())
    pair_expectation = inner(state, apply_word(state, (0, 0), (True, True)))
    pair_expectation += inner(state, apply_word(state, (0, 0), (False, False)))
    bare = frequency * ((p**2 + q**2) * number + p * q * pair_expectation)
    scalar = frequency * q**2 * norm_squared(state)
    assert frequency * norm_squared(output) == bare + scalar
    print(f"normal ordering adds the weighted squeezed scalar {frequency * q**2}")


def main():
    b = ((Q(1, 3), Q(2, 5), 0), (Q(2, 5), -Q(1, 4), Q(3, 7)), (0, Q(3, 7), Q(1, 6)))
    state = {(2, 0, 0): Q(2, 3), (0, 1, 1): -Q(3, 8), (0, 0, 2): Q(3, 11)}
    bb = tuple(tuple(sum(x * y for x, y in zip(r, s)) for s in b) for r in b)
    up = apply_quadratic(state, b, (True, True))
    down = apply_quadratic(state, b, (False, False))
    number = apply_quadratic(state, bb, (False, True))
    hs_squared = sum(value**2 for row in b for value in row)
    base = 2 * hs_squared * norm_squared(state)
    remainder = 4 * inner(state, number)
    assert remainder >= 0
    assert norm_squared(up) - norm_squared(down) == base + remainder
    print(f"pair commutator lower bound={base}, number contribution={remainder}")

    for mode_count in (2, 8, 32):
        occupied = {(1,) + (0,) * (mode_count - 1): 1}
        scalar_direction = {(3,) + (0,) * (mode_count - 1): 1}
        pairs = tuple(tuple(int(i == j and i > 0) for j in range(mode_count))
                      for i in range(mode_count))
        output = apply_quadratic(occupied, pairs, (True, True))
        assert inner(output, scalar_direction) == 0
        assert norm_squared(output) == 2 * (mode_count - 1)
    print("independent added pairs grow in the direction orthogonal to scalar subtraction")
    verify_squeezed_form()


if __name__ == "__main__":
    main()
