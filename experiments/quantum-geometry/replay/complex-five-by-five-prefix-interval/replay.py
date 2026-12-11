"""Exact finite checks for the R203 witness and R204 upper endpoint."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import isqrt, prod

N = 5
INDICES = range(N)


def wedge(a, b):
    return {(a, b): 1, (b, a): -1}


R202 = (wedge(0, 1) | {(4, 4): 1}, wedge(0, 2), wedge(0, 3), wedge(1, 2), wedge(1, 3))
R203 = (wedge(1, 2) | wedge(3, 4), *(wedge(0, j) for j in range(1, N)))


def check(condition, description):
    if not condition:
        raise AssertionError(description)


# Sparse real polynomials use sorted variable multisets as monomials.
# The R203 arithmetic keeps the real and imaginary parts as separate polynomials.
def add(*polynomials):
    result = Counter()
    for polynomial in polynomials:
        result.update(polynomial)
    return {key: value for key, value in result.items() if value}


def scale(polynomial, coefficient):
    return {key: coefficient * value for key, value in polynomial.items() if coefficient}


def multiply(left, right):
    result = Counter()
    for (key, value), (other, coefficient) in product(left.items(), right.items()):
        result[tuple(sorted(key + other))] += value * coefficient
    return {key: value for key, value in result.items() if value}


def complex_add(*terms):
    return tuple(add(*parts) for parts in zip(*terms))


def complex_scale(value, coefficient):
    return tuple(scale(part, coefficient) for part in value)


def conjugate(value):
    real, imag = value
    return real, scale(imag, -1)


def complex_multiply(left, right):
    a, b = left
    c, d = right
    return (
        add(multiply(a, c), scale(multiply(b, d), -1)),
        add(multiply(a, d), multiply(b, c)),
    )


def squared_abs(value):
    return add(*(multiply(part, part) for part in value))


def squared_norm(vector):
    return add(*(squared_abs(value) for value in vector))


def pairing(left, right):
    return complex_add(*(complex_multiply(conjugate(a), b) for a, b in zip(left, right)))


def determinant3(rows):
    terms = []
    for order in permutations(range(3)):
        inversions = sum(order[a] > order[b] for a, b in combinations(range(3), 2))
        a, b, c = (row[column] for row, column in zip(rows, order))
        terms.append(complex_scale(complex_multiply(complex_multiply(a, b), c), (-1)**inversions))
    return complex_add(*terms)


def variable(index):
    return ({(2 * index,): 1}, {(2 * index + 1,): 1})


def frobenius(left, right):
    return sum(value * right.get(key, 0) for key, value in left.items())


def verify_witness():
    weights = (4, 2, 2, 2, 2)
    pairs = ((1, 2), *((0, j) for j in range(1, N)))
    check(sum(weights) == 12, "R203 total weight")
    for i, j in product(INDICES, repeat=2):
        check(R203[i].get(pairs[j], 0) == (i == j), ("coordinate reading", i, j))
        dual = sum(weight * R203[i].get(pair, 0) * R203[j].get(pair, 0)
                   for pair, weight in zip(pairs, weights))
        check(dual == frobenius(R203[i], R203[j]), ("supporting-plane dual", i, j))

    u = tuple(variable(i) for i in INDICES)
    v = tuple(variable(N + i) for i in INDICES)
    p, q = u[1:], v[1:]
    # r = J* conjugate(p), with J the skew form in the first mode.
    r = (complex_scale(conjugate(p[1]), -1), conjugate(p[0]),
         complex_scale(conjugate(p[3]), -1), conjugate(p[2]))
    p_norm = squared_norm(p)
    check(squared_norm(r) == p_norm and pairing(p, r) == ({}, {}), "r and p")
    readings = [
        complex_add(*(complex_scale(complex_multiply(u[i], v[j]), value)
                      for (i, j), value in mode.items()))
        for mode in R203
    ]
    check(pairing(r, q) == readings[0], "skew-form reading")
    inner_squared = squared_abs(pairing(u, v))
    deficit = add(multiply(squared_norm(u), squared_norm(v)), scale(squared_norm(readings), -1))
    check(deficit == add(
        inner_squared, multiply(p_norm, squared_norm(q)),
        scale(squared_abs(pairing(p, q)), -1), scale(squared_abs(pairing(r, q)), -1),
    ), "Bessel deficit identity")

    minors = [determinant3(rows) for rows in combinations(zip(p, r, q), 3)]
    check(multiply(p_norm, deficit) == add(multiply(p_norm, inner_squared), squared_norm(minors)),
          "multiplied deficit sum of squares")
    at_p_zero = {
        monomial: value for monomial, value in deficit.items()
        if all(index < 2 or index >= 2 * N for index in monomial)
    }
    check(at_p_zero == multiply(squared_abs(u[0]), squared_abs(v[0])), "deficit at p = 0")


def haar_moment(bar, plain, dimension):
    """Balanced moment of degree (k,k) for k in {0,1,2}."""
    matches = sum(all(i == j for i, j in zip(order, plain)) for order in permutations(bar))
    return Q(matches, prod(range(dimension, dimension + len(bar))))


LATITUDE = Q(1, 6)
ATOM_WEIGHT = Q(1, 25)


def latitude_moment(bar, plain):
    other_bar = tuple(i for i in bar if i != 0)
    other_plain = tuple(i for i in plain if i != 0)
    if len(other_bar) != len(other_plain):
        return Q(0)
    k = len(other_bar)
    radial_weight = LATITUDE**(len(bar) - k) * (1 - LATITUDE)**k
    return radial_weight * haar_moment(other_bar, other_plain, N - 1)


def verify_quadrature():
    for degree in range(3):
        for indices in product(INDICES, repeat=2 * degree):
            bar, plain = indices[:degree], indices[degree:]
            at_atom = all(i == 0 for i in indices)
            mixture = ATOM_WEIGHT * at_atom + (1 - ATOM_WEIGHT) * latitude_moment(bar, plain)
            check(mixture == haar_moment(bar, plain, N), ("quadrature", bar, plain))
    first = haar_moment((0,), (0,), N)
    second = haar_moment((0, 0), (0, 0), N)
    check(36 * second - 12 * first + 1 == 1, "Haar mean of (6t-1)^2")
    check((6 - 1)**2 == 25 and (6 * LATITUDE - 1)**2 == 0, "quadrature node values")


def verify_chern_arithmetic():
    one, a, b = {(): 1}, {(0,): 1}, {(1,): 1}
    inverse = [one, scale(a, -1)]
    for _ in range(2, 5):
        inverse.append(scale(add(multiply(a, inverse[-1]), multiply(b, inverse[-2])), -1))
    fourth = {(0, 0, 0, 0): 1, (0, 0, 1): -3, (1, 1): 1}
    check(inverse[4] == fourth, "fourth inverse Chern coefficient")
    twice_b_minus_three_a_squared = add(scale(b, 2), scale(multiply(a, a), -3))
    check(multiply(twice_b_minus_three_a_squared, twice_b_minus_three_a_squared)
          == add(scale(fourth, 4), {(0, 0, 0, 0): 5}), "Chern discriminant identity")
    check(isqrt(5)**2 < 5, "nonsquare Chern discriminant factor")


def verify_endpoint():
    half = Q(1, 2)
    lower, upper = Q(373, 25), 15
    deficit_bound = Q(223, 200)
    discriminant = upper**2 - 4 * deficit_bound
    check(discriminant == Q(11027, 50) and 0 < 2 * lower - upper, "positive square-root branch")
    check((2 * lower - upper)**2 < discriminant < upper**2, "lower < upper endpoint < 15")
    mean_bound = deficit_bound / 75
    check(2 < lower / N - 2 * mean_bound and Q(upper, N) + 2 * mean_bound < 4,
          "integer rank halfway between adjacent ranks")
    half_defect = half * (1 - half)
    marginal_bound = Q(2, 5) * deficit_bound - 30 * ATOM_WEIGHT * half_defect
    check(marginal_bound == Q(73, 500), "permuted marginal bound")
    trace_distance = Q(171, 500)
    check(Q(4, 5) * marginal_bound < trace_distance**2, "trace deviation")
    other_defect = deficit_bound / 3 - half_defect
    rounding_distance = Q(71, 500)
    check(2 * other_defect < half and other_defect < rounding_distance * (1 - rounding_distance),
          "concentrated rounding")
    check(trace_distance + rounding_distance == lower / N - Q(5, 2),
          "strict separation from half-integer trace")


def verify_worked_moments(modes, spectrum, marginal, expected_defect):
    marginal_square_sum = 0
    for i, j in product(INDICES, repeat=2):
        check(frobenius(modes[i], modes[j]) == spectrum[i] * (i == j),
              ("mode Gram", spectrum, i, j))
        right = sum(mode.get((k, i), 0) * mode.get((k, j), 0) for mode in modes for k in INDICES)
        left = sum(mode.get((i, k), 0) * mode.get((j, k), 0) for mode in modes for k in INDICES)
        check(right == left == marginal[i] * (i == j), ("marginals", spectrum, i, j))
        marginal_square_sum += right**2 + left**2
    mean_defect = Q(sum(spectrum), N) - Q(marginal_square_sum, N * (N + 1))
    check(mean_defect == expected_defect, ("worked mean defect", spectrum))


def main():
    verify_witness()
    verify_worked_moments(R202, (3, 2, 2, 2, 2), (3, 3, 2, 2, 1), Q(2, 5))
    verify_worked_moments(R203, (4, 2, 2, 2, 2), (4, 2, 2, 2, 2), Q(4, 15))
    verify_quadrature()
    verify_chern_arithmetic()
    verify_endpoint()
    print("PASS Complex deficit polynomials, spectrum (4, 2, 2, 2, 2), and 25 dual entries")
    print("PASS 25 second and 625 fourth moments, Chern and endpoint arithmetic")
    print("PASS Worked mean defects 2/5 and 4/15")


if __name__ == "__main__":
    main()
