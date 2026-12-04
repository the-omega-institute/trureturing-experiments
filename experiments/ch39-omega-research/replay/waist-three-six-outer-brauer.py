"""Check unramified outer cosine algebras and their two-place evaluations."""

from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import fmpq_poly, nmod_poly


# Each witness gives the fixed coordinate and the residue of the other.
# At 7 the fixed coordinate is a. At 227 it is b.
WITNESSES = {
    (4, -1): (((48, 2), (6, 4)), ((2, 131), (226, 94))),
    (4, 1): (((48, 5), (6, 5)), ((2, 109), (226, 99))),
    (6, -1): (((48, 5), (6, 5)), ((0, 33), (226, 188))),
    (6, 1): (((2, 3), (6, 3)), ((0, 33), (226, 225))),
}
INERT_REDUCTIONS = {
    (4, -1): ((19, 23), (19, 23)),
    (4, 1): ((23, 19), (19, 19)),
    (6, -1): ((23, 19), (19, 19)),
    (6, 1): ((43, 19), (19, 19)),
}


def evaluate(row, value):
    result = 0
    for coefficient in reversed(row):
        result = result * value + coefficient
    return result


def check_zero_divisors(rows):
    for point in (-1, 1):
        specialized = fmpq_poly([evaluate(row, point) for row in rows])
        assert specialized.degree() == 20
        factors = specialized.factor()[1]
        assert sorted(multiplicity for _, multiplicity in factors) == [2, 4, 4]
        for factor, _ in factors:
            assert factor.degree() == 2
            constant, linear, quadratic = factor.coeffs()
            negative_discriminant = 4*constant*quadratic-linear**2
            assert negative_discriminant > 0 and negative_discriminant.denominator == 1
            assert isqrt(int(negative_discriminant))**2 == negative_discriminant


def check_evaluation(rows, prime, witnesses):
    for expected, (fixed, residue) in enumerate(witnesses):
        value = 1 - fixed*fixed
        assert value != 0 and (fixed*fixed+1) % prime != 0
        valuation = 0
        while value % prime == 0:
            value //= prime
            valuation += 1
        assert valuation % 2 == expected
        assert (1-residue*residue) % prime != 0
        coefficients = [evaluate(row, fixed) for row in rows]
        assert any(coefficients)
        while all(coefficient % prime == 0 for coefficient in coefficients):
            coefficients = [coefficient//prime for coefficient in coefficients]
        residual = nmod_poly(coefficients, prime)
        assert not residual(residue)
        assert residual.derivative()(residue)


def check_zero_and_infinity(rows, primes):
    for power, prime in zip((0, 20), primes, strict=True):
        coefficients = [row[power] for row in rows]
        specialized = fmpq_poly(coefficients)
        assert specialized.degree() == 20
        factors = specialized.factor()[1]
        assert len(factors) == 1 and factors[0][0].degree() == 20
        reduction = nmod_poly(coefficients, prime)
        assert prime % 4 == 3 and reduction.degree() == 20
        assert reduction.gcd(reduction.derivative()).degree() == 0
        assert any(factor.degree() % 2 for factor, _ in reduction.factor()[1])


def certify(index, middle, rows):
    transposed = list(zip(*rows, strict=True))
    check_zero_divisors(rows)
    check_zero_divisors(transposed)
    first, second = WITNESSES[index, middle]
    check_evaluation(rows, 7, first)
    check_evaluation(transposed, 227, second)
    first_inert, second_inert = INERT_REDUCTIONS[index, middle]
    check_zero_and_infinity(rows, first_inert)
    check_zero_and_infinity(transposed, second_inert)
    print(f"Target {index}, middle {middle:+d}, the two classes extend and "
          "their evaluations vary separately at 7 and 227. "
          "Zero and infinity fibres have odd-degree inert reduction witnesses.", flush=True)


if __name__ == "__main__":
    source = Path(__file__).with_name("waist-three-six-projective-fibre-bound.py")
    for index, middle, rows in run_path(str(source))["select_components"]():
        certify(index, middle, rows)
