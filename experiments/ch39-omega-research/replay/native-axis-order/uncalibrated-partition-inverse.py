"""Exact batch-depth identification for an unknown common positive amplitude.

A batch retains one random partition of the six labeled prime clocks and a known
Hurwitz frame. Each reset redraws the two equiprobable block heights and offsets.
The three settings and the calibrated nonzero response factors are as in the
sibling repeated-orthogonality replay. Exact transcript probabilities for all
labeled schedules of length k give the mixed moments through total degree k.

Run with Python and python-flint 0.9.0. The sibling JSON supplies free rational
coefficients. All remaining weights and coefficients are uniquely defined by
nonsingular systems over the actual model coordinates and enclosed using Arb.
"""

import json
from fractions import Fraction
from importlib import import_module
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

model = import_module("repeated-orthogonality-partition-law")


def exact(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def evaluate(points, budget):
    exponents = [(a, b, c) for a in range(budget + 1)
                 for b in range(budget + 1 - a)
                 for c in range(budget + 1 - a - b)]
    degrees = [sum(term) for term in exponents]
    matrix = arb_mat([[x**a * y**b * z**c for x, y, z in points]
                      for a, b, c in exponents])
    return degrees, matrix


def solve_nonsingular(matrix, rhs):
    assert matrix.nrows() == matrix.ncols() and not matrix.det().contains(0)
    return matrix.solve(arb_mat([[value] for value in rhs]))


def unpack(witness, pivots, size, denominator):
    free = [i for i in range(size) if i not in pivots]
    assert len(set(pivots)) == len(pivots) and len(free) + len(pivots) == size
    values = [arb(0) for _ in range(size)]
    for index, numerator in zip(free, witness["free_numerators"], strict=True):
        values[index] = arb(numerator) / denominator
    return free, values


def verify_collision(points, witness):
    degrees, matrix = evaluate(points, 9)
    count = len(points)
    ratio = exact(witness["ratio"])
    assert witness["ratio"] == "101/100"
    # D scales degree d by ratio**d. B=(D-I)A/(ratio-1).
    divisors = [sum((ratio**j for j in range(d)), arb(0)) for d in degrees]
    pivots = witness["pivots"]
    free, q = unpack(witness, pivots, count, witness["denominator"])
    system = []
    rhs = []
    for i, divisor in enumerate(divisors):
        row = [matrix[i, j] for j in range(count)]
        system.append(row + [-divisor * row[j] for j in pivots])
        rhs.append(divisor * sum((row[j] * q[j] for j in free), arb(0)))
    system.append([0] * count + [1] * len(pivots))
    rhs.append(1 - sum(q))
    solution = solve_nonsingular(arb_mat(system), rhs)
    for k, index in enumerate(pivots):
        q[index] = solution[count + k, 0]
    # The constant moment gives sum(u)=0. Therefore both laws are normalized.
    p = [q[j] + (ratio - 1) * solution[j, 0] for j in range(count)]
    for weights, key in [(p, "min_p_lower"), (q, "min_q_lower")]:
        lower = exact(witness[key])
        assert lower > 0 and all(value > lower for value in weights)
    delta = sum((pi - qi) * z for pi, qi, (_, _, z) in zip(p, q, points, strict=True))
    assert delta > exact(witness["third_mean_difference_lower"]) > 0
    # A p = D A q, hence the measured moments agree at amplitudes 1/2 and 101/200.
    print("Nine trials: distinct full-support laws, unscaled third means differ by", delta)


def verify_separators(points, certificate):
    degrees, matrix = evaluate(points, 10)
    count = len(points)
    pivots = certificate["pivot_monomial_indices"]
    assert len(pivots) == count
    pivot_matrix = arb_mat([[matrix[j, i] for j in pivots] for i in range(count)])
    previous = Fraction(0)
    for witness in certificate["rows"]:
        lo, hi = map(Fraction, witness["interval"])
        assert lo == previous and lo < hi <= 1
        previous = hi
        free, coefficients = unpack(witness, pivots, len(degrees), certificate["denominator"])
        rhs = [-sum(matrix[j, i] * coefficients[j] for j in free) for i in range(count)]
        solved = solve_nonsingular(pivot_matrix, rhs)
        for k, index in enumerate(pivots):
            coefficients[index] = solved[k, 0]
        # F(x)=0 at every node. The same nonsingular 203-row minor certifies
        # uniqueness of the weights at equal amplitude from degree-ten moments.
        # G(t)=F(tx)/(1-t) extends polynomially to t=1. Express G on [lo,hi]
        # in the degree-nine Bernstein basis, whose nonnegative terms sum to 1.
        transform = [[sum(Fraction(comb(k, i) * comb(j, i), comb(9, i)) *
                          lo**(k-i) * (hi-lo)**i for i in range(min(k, j) + 1))
                      for k in range(10)] for j in range(10)]
        bernstein = arb_mat([[exact(x) for x in row] for row in transform])
        lower = exact(witness["margin_lower"])
        assert lower > 0
        for node in range(count):
            homogeneous = [arb(0) for _ in range(11)]
            for j, degree in enumerate(degrees):
                homogeneous[degree] += coefficients[j] * matrix[j, node]
            quotient = arb_mat([[-sum(homogeneous[k+1:])] for k in range(10)])
            bounds = bernstein * quotient
            assert all(bounds[j, 0] > lower for j in range(10))
        print("Ten trials:", lo, hi, "all", 10 * count, "Bernstein coefficients exceed", lower)
    assert previous == 1


def main():
    ctx.prec = 640
    data = json.loads(Path(__file__).with_name("uncalibrated-partition-witnesses.json").read_text())
    partitions = model.three.partitions(6)
    coordinates, _ = model.partition_coordinates(partitions)
    points = list(zip(*coordinates, strict=True))
    assert len(points) == len(partitions) == 203
    verify_collision(points, data["nine_trial_collision"])
    verify_separators(points, data["ten_trial_separators"])


if __name__ == "__main__":
    main()
