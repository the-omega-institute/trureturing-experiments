"""Replay the retarded mass products in a finite causal matrix fixture."""

from fractions import Fraction
from hashlib import sha256
from math import exp, expm1, fsum, log, pi
from pathlib import Path
import sys


IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
STRICTLY_LOWER = ((0, 0, 0), (2, 0, 0), (-1, 3, 0))


def multiply(left, right):
    return tuple(tuple(sum(entry * coefficient for entry, coefficient in zip(row, column, strict=True))
                       for column in zip(*right, strict=True)) for row in left)


POWER_BASIS = (IDENTITY, STRICTLY_LOWER, multiply(STRICTLY_LOWER, STRICTLY_LOWER))


def from_coefficients(coefficients):
    return tuple(tuple(sum(coefficient * power[i][j] for coefficient, power in zip(coefficients, POWER_BASIS, strict=True))
                       for j in range(3)) for i in range(3))


def resolvent(z, mass):
    inverse_diagonal = 1 / (z + mass)
    return from_coefficients((inverse_diagonal, -inverse_diagonal**2, inverse_diagonal**3))


def verify_rational_products():
    z, pole = Fraction(4), Fraction(2)
    for s, t in ((-pole, Fraction(0)), (-pole, Fraction(3, 2)), (Fraction(5), Fraction(5))):
        first, second = resolvent(z, s), resolvent(z, t)
        product = multiply(first, second)
        assert product == multiply(second, first)
        if s != t:
            # Integrate the three coefficients of (P+r)^(-2) over the
            # affine segment r=(1-u)s+ut, using exact antiderivatives.
            column = tuple((-1)**j * ((z+s)**(-j-1) - (z+t)**(-j-1)) / (t-s) for j in range(3))
            assert product == from_coefficients(column)
            for i in range(3):
                for j in range(3):
                    assert first[i][j] - second[i][j] == (t-s) * product[i][j]
        else:
            diagonal = tuple((-1)**j * (j+1) / (z+s)**(j+2) for j in range(3))
            assert product == from_coefficients(diagonal)


def stable_mass_integrals(z, constant, panels):
    # s=exp(u)-1. Above u=32 the bound sigma(s) <= 2/(pi^2*s)
    # controls all three omitted integrals by 2/[pi^2*j*s_max^j].
    upper = 32.0
    step = upper / panels
    samples = [[], [], []]
    for index in range(1, panels+1):
        u = step * index
        s = expm1(u)
        spectral_density = (s/2) / ((constant+(s/2)*log(s))**2 + (pi*s/2)**2)
        quadrature_weight = 1 if index == panels else 4 if index % 2 else 2
        for power, values in enumerate(samples, 1):
            values.append(quadrature_weight * exp(u) * spectral_density / (z+s)**power)
    return tuple(step * fsum(values) / 3 for values in samples)


def verify_signed_inverse():
    # At mu=1 and C=log(2), z=2 is the pole. A Jordan block tests
    # the first two matrix functional coefficients in addition to the scalar value.
    pole, z = 2.0, 4.0
    constant = log(2)
    residue = 2 / (1 + log(pole))
    approximate = stable_mass_integrals(z, constant, 2**14)
    refined = stable_mass_integrals(z, constant, 2**16)
    assert max(abs(a-b) for a, b in zip(approximate, refined, strict=True)) < 3e-9
    signed = from_coefficients(tuple((-1)**j * (residue / (z-pole)**(j+1) - refined[j]) for j in range(3)))
    logarithm = from_coefficients((log(z), 1/z, -1/(2*z*z)))
    principal = from_coefficients((z, 1, 0))
    principal_logarithm = multiply(principal, logarithm)
    denominator = tuple(tuple(principal_logarithm[i][j]/2 - constant*IDENTITY[i][j] for j in range(3)) for i in range(3))
    products = (multiply(denominator, signed), multiply(signed, denominator))
    for product in products:
        assert max(abs(product[i][j]-IDENTITY[i][j]) for i in range(3) for j in range(3)) < 3e-9
    assert signed[0][1] == signed[0][2] == signed[1][2] == 0
    assert signed[2][0] != 0


def main():
    default = Path(__file__).resolve().parent.parent / 'radiation-frozen-spacetime-response' / 'README.md'
    paths = [Path(argument) for argument in sys.argv[1:]]
    assert len(paths) <= 1
    source = paths[0] if paths else default
    assert sha256(source.read_bytes()).hexdigest() == '2913037103ed635fe8cb8c6d6ece2d36a9ef19ec6693899f159aafb5ef655658'
    verify_rational_products()
    verify_signed_inverse()
    print('Exact rational resolvent products and signed lower-triangular inverse passed')


if __name__ == '__main__':
    main()
