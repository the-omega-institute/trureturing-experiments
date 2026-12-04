"""Replay the bounded-height enumeration and the finite inert-prime search."""

from fractions import Fraction
from math import gcd, isqrt


def add(left, right):
    if left is None:
        return right
    u, w = left
    v, z = right
    if u == v and w == -z:
        return None
    if left == right:
        slope = (3*u*u-8*u+12)/(2*w)
    else:
        slope = (z-w)/(v-u)
    coordinate = slope**2 + 4-u-v
    return coordinate, slope*(u-coordinate)-w


def small_points():
    points = set()
    for numerator in range(15):
        for denominator in range(1, 15):
            if gcd(numerator, denominator) != 1:
                continue
            u = Fraction(numerator, denominator)
            square = u*(u*u-4*u+12)
            top, bottom = square.as_integer_ratio()
            top_root, bottom_root = isqrt(top), isqrt(bottom)
            if top_root**2 == top and bottom_root**2 == bottom:
                points.add((u, Fraction(top_root, bottom_root)))
    return points


def inert_primes(bound):
    prime = bytearray([1])*bound
    prime[:2] = b"\0\0"
    for candidate in range(2, isqrt(bound-1)+1):
        if prime[candidate]:
            for composite in range(candidate*candidate, bound, candidate):
                prime[composite] = 0
    return tuple(candidate for candidate in range(3, bound, 4) if prime[candidate])


def has_obstruction(factors, primes):
    for prime in primes:
        for value in factors:
            valuation = 0
            while value % prime == 0:
                valuation += 1
                value //= prime
            if valuation % 2:
                return True
    return False


def acute_parameters(point):
    u, w = point
    if u in (0, 2):
        return
    for signed in (w, -w):
        parameter = (signed+2*u)/(u*(u-2))
        if parameter > 0:
            parameter = min(parameter, 1/(2*parameter))
            cosine = 1 - 2*parameter/(1+2*parameter**2)
            if 0 < cosine < 1 and cosine**2*(1+cosine) > 1:
                yield parameter


def main():
    assert 2304**64 * 121**3 * 169 < 15**192
    assert small_points() == {(0, 0), (1, 3), (2, 4), (6, 12), (12, 36)}
    generator = (Fraction(6), Fraction(12))
    torsion = (Fraction(0), Fraction(0))
    assert add(generator, generator) == (1, 3)
    assert add(generator, torsion) == (2, -4)
    assert add(add(generator, generator), torsion) == (12, -36)
    primes = inert_primes(20000)
    tested = set()
    point = None
    for _ in range(240):
        point = add(point, generator)
        for translated in (point, add(point, torsion)):
            for parameter in acute_parameters(translated):
                if parameter in tested:
                    continue
                tested.add(parameter)
                a, b = parameter.as_integer_ratio()
                assert has_obstruction((a, b, 2*a*a-a*b+b*b), primes)
    assert len(tested) == 42
    print("Certified the height enumeration and 42 inert-prime obstructions through |n|=240.")


if __name__ == "__main__":
    main()
