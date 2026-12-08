#!/usr/bin/env python3
"""Check the offset pencil identities and the integer Gaussian cancellation."""

from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

from sympy import I, expand, symbols


def prime_powers(value):
    divisor = 2
    while divisor * divisor <= value:
        exponent = 0
        while value % divisor == 0:
            value //= divisor
            exponent += 1
        if exponent:
            yield divisor, exponent
        divisor += 1 if divisor == 2 else 2
    if value > 1:
        yield value, 1


def verify_norm(left, right):
    a, b = left
    x, y = right
    numerator, denominator = x*b-a*y, b*y+a*x
    cancellation = gcd(numerator, denominator)
    first_norm, second_norm = a*a+b*b, x*x+y*y
    assert numerator**2 + denominator**2 == first_norm*second_norm
    reduced_norm = (numerator//cancellation)**2 + (denominator//cancellation)**2
    first = dict(prime_powers(first_norm))
    second = dict(prime_powers(second_norm))
    expected_common = {}
    expected_reduced = {}
    for prime in first.keys() | second.keys():
        e, f = first.get(prime, 0), second.get(prime, 0)
        common = min(e, f) if numerator % prime == 0 else 0
        if common:
            expected_common[prime] = common
            if prime == 2:
                assert common == 1 and all(coordinate % 2 for coordinate in (a,b,x,y))
            else:
                assert prime % 4 == 1 and denominator % prime == 0
        residual = e+f-2*common
        if residual:
            expected_reduced[prime] = residual
    assert dict(prime_powers(cancellation)) == expected_common
    assert dict(prime_powers(reduced_norm)) == expected_reduced


def main():
    a, b, x, y = symbols("a b x y")
    numerator, denominator = x*b-a*y, b*y+a*x
    assert expand(denominator + I*numerator - (b-I*a)*(y+I*x)) == 0
    assert expand(numerator - I*denominator + I*(a+I*b)*(x-I*y)) == 0
    assert expand(numerator + I*denominator - I*(a-I*b)*(x+I*y)) == 0
    powers = [Fraction(48, 2*degree-8) for degree in (68,72,84,88)]
    assert powers == [Fraction(3,8), Fraction(6,17), Fraction(3,10), Fraction(2,7)]
    print("Exact Gaussian section identities and all four residual height exponents verified.")
    rng = Random(17)
    primitive = [(u,v) for u,v in product(range(-18,19), repeat=2) if gcd(u,v) == 1]
    for _ in range(12000):
        verify_norm(rng.choice(primitive), rng.choice(primitive))
    print("12000 primitive pairs verify the exact Gaussian gcd and reduced norm valuations.")


if __name__ == "__main__":
    main()
