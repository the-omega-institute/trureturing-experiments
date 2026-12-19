#!/usr/bin/env python3
"""Check derivative and positive kernel factorization for charged reciprocals."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import exp, isclose, sqrt
from pathlib import Path


def replay():
    count = 0
    for r, h, scalar, charge, exponent in product(
        (0.2, 1.0, 4.0), (0.3, 1.2), (0.7, 2.0), (-0.4, 1.5), (-2.0, 0.5, 4.0)
    ):
        a = 1 + h*r + h*scalar*charge**2/r
        x = 2*h*exp(exponent)/r
        w = x/(r*(a+x)**2)
        assert 0 < w <= 1/(4*r*a) <= 1/(4*h*scalar*charge**2)
        step = 1e-5*r
        finite = (1/(a+x*exp(-step/r)) - 1/(a+x*exp(step/r)))/(2*step)
        assert isclose(finite, w, rel_tol=2e-7)
        count += 2

    # Exact Loewner quotients; verify diagonal by the derivative formula.
    c_values = [Fraction(2), Fraction(7, 3), Fraction(5)]
    alpha_values = [Fraction(1, 3), Fraction(2), Fraction(4)]
    charges = [Fraction(1, 4), Fraction(2, 3), Fraction(5, 4), Fraction(3)]
    for c, alpha, u, v in product(c_values, alpha_values, charges, charges):
        b_u, b_v = 1/(c+u*alpha), 1/(c+v*alpha)
        if u != v:
            assert (b_u-b_v)/(u-v) == -alpha*b_u*b_v
        assert alpha*b_u*b_u <= 1/(4*u)
        count += 1

    # Model an isometry from a two-dimensional space into a three-point
    # quadrature space. The resulting block difference kernel is a Gram matrix.
    coherent = [[1/sqrt(2), 1/sqrt(6)],
                [1/sqrt(2), -1/sqrt(6)],
                [0.0, 2/sqrt(6)]]
    u_values = [0.25, 0.7, 1.3, 2.0]
    c = [1.2, 3.0, 4.0]
    alpha = [0.3, 1.5, 5.0]
    factors = [[sqrt(a)/(base+u*a) for a, base in zip(alpha,c)] for u in u_values]
    kernel = [
        [
            sum(coherent[z][i]*coherent[z][j]*factors[k][z]*factors[l][z] for z in range(3))
            for l in range(4) for j in range(2)
        ] for k in range(4) for i in range(2)
    ]
    for v in ((1, -2, 3, -4, 5, -6, 7, -8), (1, 1, 1, 1, -1, -1, -1, -1)):
        for subset in ((0,), (1, 3), (0, 1, 2, 3)):
            indices = [2*k+i for k in subset for i in range(2)]
            quadratic = sum(v[i]*v[j]*kernel[i][j] for i in indices for j in indices)
            gram = sum(sum(v[2*k+i]*coherent[z][i]*factors[k][z]
                           for k in subset for i in range(2)) ** 2 for z in range(3))
            assert quadratic >= -1e-12
            assert isclose(quadratic, gram, rel_tol=1e-10, abs_tol=1e-12)
            count += 2
    print(f"{count} finite fixtures passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    path = root / "radiation-charged-reciprocal-spectrum" / "README.md"
    assert sha256(path.read_bytes()).hexdigest() == "3e9a1e4f043b33fc384ad5d36c9a944b7a017a99d289622891a4538877819663"
    print("Pinned source verified: 1")
    replay()
