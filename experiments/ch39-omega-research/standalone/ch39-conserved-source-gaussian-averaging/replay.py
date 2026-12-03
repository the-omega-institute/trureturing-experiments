"""Exact finite checks for the Gaussian source-block calculations."""

from fractions import Fraction as Q
from math import comb, isqrt
import json


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(lrow, rrow))
                 for lrow, rrow in zip(left, right))


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def product(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col))
                       for col in zip(*right)) for row in left)


def det(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def inverse(matrix):
    (a, b), (c, d) = matrix
    return scale(1 / det(matrix), ((d, -b), (-c, a)))


def check_block():
    kernels = (((Q(2), Q(1)), (Q(1), Q(1))),
               ((Q(4), Q(0)), (Q(0), Q(1))))
    forces = (((Q(1),), (Q(0),)), ((Q(0),), (Q(1),)))
    inverses = [inverse(k) for k in kernels]
    means = [product(c, b) for c, b in zip(inverses, forces)]
    energies = [product(tuple(zip(*b)), mean)[0][0]
                for b, mean in zip(forces, means)]
    assert energies == [1, 1]
    roots = [isqrt(det(k).numerator) for k in kernels]
    assert [root * root for root in roots] == [det(k) for k in kernels]
    weights = [Q(1, 2 * root) for root in roots]
    probs = [w / sum(weights) for w in weights]
    assert probs == [Q(2, 3), Q(1, 3)]

    average = add(*[scale(p, k) for p, k in zip(probs, kernels)])
    average_inverse = add(*[scale(p, c) for p, c in zip(probs, inverses)])
    delta = add(average_inverse, scale(-1, inverse(average)))
    square_terms = []
    for p, k, c in zip(probs, kernels, inverses):
        difference = add(c, scale(-1, inverse(average)))
        square_terms.append(scale(p, product(product(difference, k), difference)))
    assert delta == add(*square_terms)
    assert delta[0][0] > 0 and det(delta) == Q(1, 180)

    mean = add(*[scale(p, m) for p, m in zip(probs, means)])
    raw = add(*[scale(p, product(m, tuple(zip(*m)))) for p, m in zip(probs, means)])
    covariance = add(raw, scale(-1, product(mean, tuple(zip(*mean)))))
    assert covariance == scale(Q(2, 9), ((1, -2), (-2, 4)))
    connected = add(average_inverse, covariance)
    assert connected == ((Q(35, 36), Q(-10, 9)), (Q(-10, 9), Q(23, 9)))
    return {"probabilities": [str(p) for p in probs],
            "inverse_averaging_gap_determinant": str(det(delta)),
            "connected_covariance": [[str(x) for x in row] for row in connected]}


def inverse_moment(alpha, power, t):
    """Return the rational coefficients of 1 and log((1+t)/t)."""
    constant = logarithm = Q(0)
    # Integrate alpha*a**(alpha-1)/(a+t)**power by u=a+t.
    for j in range(alpha):
        prefactor = alpha * comb(alpha - 1, j) * (-t) ** (alpha - 1 - j)
        exponent = j - power + 1
        if exponent == 0:
            logarithm += prefactor
        else:
            primitive_difference = ((1 + t) ** exponent - t ** exponent) / exponent
            constant += prefactor * primitive_difference
    return constant, logarithm


def check_tails():
    for t in (Q(1), Q(1, 63), Q(1, 1023)):
        expected = {
            (1, 1): (0, 1), (1, 2): (1 / (t * (1 + t)), 0),
            (2, 1): (2, -2 * t), (2, 2): (-2 / (1 + t), 2),
            (3, 1): (Q(3, 2) - 3 * t, 3 * t * t),
            (3, 2): (3 * (1 + t / (1 + t)), -6 * t),
        }
        for (alpha, power), coefficients in expected.items():
            assert inverse_moment(alpha, power, t) == coefficients

        # On x<t the mass is t**2, and on x>=t the inverse integrand is 2.
        inner_mass = t * t
        inner_response = inner_mass / (t * t)
        outer_response = 2 * (1 - t)
        assert inner_response + outer_response == 3 - 2 * t
        assert inner_response - 2 * t == 1 - 2 * t

    normalizer = inverse_moment(3, 1, Q(1, 1023))
    assert normalizer[0] > 0 and normalizer[1] > 0
    return {"real_dimension": 2,
            "checked_cumulative_powers": [1, 2, 3],
            "moving_tail_integrated_residue": "3-2*t",
            "moving_tail_pointwise_limit_integral": "2"}


if __name__ == "__main__":
    print(json.dumps({"block": check_block(), "tail": check_tails()}, sort_keys=True))
