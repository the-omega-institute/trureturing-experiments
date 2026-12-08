#!/usr/bin/env python3
"""Project the marked reset and phase equations to the first-control offset."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpz, nmod_mpoly_ctx, nmod_poly


def integral_data(polynomial):
    terms = polynomial.to_dict()
    denominator = lcm(*(int(value.denominator) for value in terms.values()))
    integral = {powers: int(value * denominator) for powers, value in terms.items()}
    content = gcd(*integral.values())
    return polynomial.degrees(), {powers: value // content for powers, value in integral.items()}


def specialize_pairs(data, prime):
    """Specialize the two first controls over P¹(F_p), retaining the transport degree."""
    (degree_t, degree_s, degree_tau), integral = data
    coefficients = [[[] for _ in range(degree_s + 1)] for _ in range(degree_tau + 1)]
    for k in range(degree_tau + 1):
        for j in range(degree_s + 1):
            coefficients[k][j] = nmod_poly([integral.get((i, j, k), 0) for i in range(degree_t + 1)], prime)
    result = {}
    for t in range(prime + 1):
        t_values = [
            nmod_poly([int(poly(t) if t < prime else poly[degree_t]) for poly in row], prime)
            for row in coefficients
        ]
        for s in range(prime + 1):
            result[t, s] = nmod_poly(
                [int(poly(s) if s < prime else poly[degree_s]) for poly in t_values], prime
            )
    return degree_tau, result


def allowed_offsets(reset, phase, prime, additional=()):
    degree_f, f_by_pair = specialize_pairs(reset, prime)
    degree_h, h_by_pair = specialize_pairs(phase, prime)
    points = [(value, 1) for value in range(prime)] + [(1, 0)]
    tests = [(square, *specialize_pairs(data, prime)) for square, data in additional]
    squares = {a * a % prime for a in range(prime)}
    allowed = set()
    for (t, s), f in f_by_pair.items():
        h = h_by_pair[t, s]
        infinity = f.degree() < degree_f and h.degree() < degree_h
        if tests:
            transports = [prime] if infinity else []
            if not f and not h:
                transports.extend(range(prime))
            else:
                transports.extend(int(value) for value, _ in f.gcd(h).roots())
            if not has_admissible_transport(transports, tests, squares, t, s, prime):
                continue
        elif not (infinity or f.gcd(h).roots()):
            continue
        a, b = points[t]
        x, y = points[s]
        numerator, denominator = (x * b - a * y) % prime, (b * y + a * x) % prime
        # The chart has no base point over a field where -1 is nonsquare.
        assert numerator or denominator
        offset = numerator * pow(denominator, -1, prime) % prime if denominator else prime
        allowed.add(offset)
    return allowed


def has_admissible_transport(transports, tests, squares, t, s, prime):
    for transport in transports:
        for square, degree, polynomials in tests:
            polynomial = polynomials[t, s]
            value = int(polynomial(transport) if transport < prime else polynomial[degree])
            if (square and value not in squares) or (not square and value):
                break
        else:
            return True
    return False


def marked_projections(reset, phase, prime, mounting, signs, index):
    # These are the degrees of the characteristic-zero main factors in the
    # bidirectional finiteness replay. Its auxiliary factors have control degree at most two.
    smaller = ((signs[2:] == (1, 1, -1) and index == 1)
               or (signs[2:] == (-1, 1, 1) and index == int(mounting < 0)))
    width = 50 if smaller else 52
    ring = nmod_mpoly_ctx.get(("t", "s", "tau"), prime, "lex")
    f, h = [ring.from_dict({powers: value % prime for powers, value in terms.items()})
            for _, terms in (reset, phase)]
    assert f.degrees() == reset[0] and h.degrees() == phase[0]
    for eliminated, degree in (("s", (48, 0, width)), ("t", (0, 48, width))):
        _, factors = f.resultant(h, eliminated).factor()
        projection, = [factor for factor, _ in factors if factor.degrees() == degree]
        yield degree, projection.to_dict()


def certified_tests(geometry, prime, ring, order, mounting, reset, phase, signs, index):
    tests = [(False, polynomial)
             for polynomial in marked_projections(reset, phase, prime, mounting, signs, index)]
    start, end, lines = geometry["geometry"](order, mounting, geometry["exact"])
    *controls, transport = ring.gens()
    for control, line in zip(controls, lines, strict=True):
        norm = geometry["arm"](start, end, line, control, transport)[6]
        terms = {
            powers: int(value.numerator) * pow(int(value.denominator), -1, prime) % prime
            for powers, value in norm.to_dict().items()
        }
        assert all(degree % 2 == 0 for degree in norm.degrees())
        tests.append((True, (norm.degrees(), terms)))
    return tests


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    marked = sys.argv[1:] == ["--marked"]
    if marked:
        primes = (59,)
    else:
        primes = tuple(map(int, sys.argv[1:])) or (3, 7, 11, 19, 23, 31, 43, 47, 59)
    assert all(prime % 4 == 3 and fmpz(prime).is_prime() for prime in primes)
    images = {prime: set() for prime in primes}
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        images_here = {prime: set() for prime in primes}
        for ring, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            f, h = integral_data(reset), integral_data(phase)
            for prime in primes:
                tests = certified_tests(geometry, prime, ring, order, mounting, f, h, signs, index) if marked else ()
                offsets = allowed_offsets(f, h, prime, tests)
                if marked:
                    omitted = sorted(set(range(prime + 1)) - offsets)
                    print(order, mounting, signs, index, len(offsets), omitted, flush=True)
                images_here[prime].update(offsets)
        for prime, offsets in images_here.items():
            # One reciprocal control sends the offset to -1/c.
            reciprocal = {(-pow(r, -1, prime)) % prime if 0 < r < prime else prime - r for r in offsets}
            symmetric = offsets | reciprocal
            images[prime].update(symmetric)
            omitted = sorted(set(range(prime + 1)) - symmetric)
            print(order, mounting, prime, len(symmetric), omitted, flush=True)
    for prime, offsets in images.items():
        omitted = sorted(set(range(prime + 1)) - offsets)
        print("all mountings", prime, len(offsets), omitted, flush=True)
