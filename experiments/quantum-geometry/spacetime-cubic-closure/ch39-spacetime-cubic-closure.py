"""Check the exact trace commutators for two noncommuting Fock quadratics."""

from fractions import Fraction
from math import factorial


def add_polynomial(left, right, scale=1):
    result = left.copy()
    for key, value in right.items():
        result[key] = result.get(key, 0) + scale * value
        if not result[key]:
            del result[key]
    return result


def multiply_polynomial(left, right):
    result = {}
    for (a, b, i, j), x in left.items():
        for (c, d, k, l), y in right.items():
            if j == k:
                key = a + c, b + d, i, l
                result[key] = result.get(key, 0) + x * y
    return {key: value for key, value in result.items() if value}


def commutator(first, second):
    return add_polynomial(
        multiply_polynomial(first, second), multiply_polynomial(second, first), -1
    )


def derivative(polynomial, axis):
    result = {}
    for key, value in polynomial.items():
        if key[axis]:
            shifted = list(key)
            shifted[axis] -= 1
            result[tuple(shifted)] = key[axis] * value
    return result


def multiply_coordinate(polynomial, axis):
    return {
        (a + (axis == 0), b + (axis == 1), i, j): value
        for (a, b, i, j), value in polynomial.items()
    }


def oscillator_rows(maximum):
    # Unnormalized occupation vectors a†^n Ω give integer matrix entries.
    number = {(0, 0, n, n): n for n in range(1, maximum + 1)}
    pairs = {}
    for n in range(maximum - 1):
        pairs[0, 0, n + 2, n] = 1
        pairs[0, 0, n, n + 2] = (n + 2) * (n + 1)
    return number, pairs


def connection_series(generator, row, order):
    # Conjugate ∂_i by exp(-sG); substituting imaginary s gives the unitary version.
    result = [{}]
    nested = row
    for degree in range(1, order + 1):
        result.append(add_polynomial({}, nested, Fraction((-1)**(degree - 1), factorial(degree))))
        nested = commutator(generator, nested)
    return result


def curvature(first, second, degree):
    result = add_polynomial(derivative(second[degree], 0), derivative(first[degree], 1), -1)
    for a in range(1, degree):
        result = add_polynomial(result, commutator(first[a], second[degree - a]))
    return result


def main():
    order = 5
    number, pairs = oscillator_rows(maximum=6)
    assert commutator(number, pairs)
    generator = add_polynomial(multiply_coordinate(number, 0), multiply_coordinate(pairs, 1))
    first = connection_series(generator, number, order)
    second = connection_series(generator, pairs, order)
    assert first[1] == number and second[1] == pairs

    bare_first = [{}, number, {}]
    bare_second = [{}, pairs, {}]
    assert curvature(bare_first, bare_second, 2) == commutator(number, pairs)
    for degree in range(1, order + 1):
        assert curvature(first, second, degree) == {}
    print(f"Nonzero bare curvature and zero conjugated curvature through degree {order} verified")


if __name__ == "__main__":
    main()
