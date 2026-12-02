#!/usr/bin/env python3
"""Certify the invariant square theta section on the adjacent-pair phase circle."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
CIRCLE = "ch39-cyclic-serre-phase-exception-set"
GEOMETRY = "ch39-cyclic-serre-explicit-first-zero-theta"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle"
CHARACTERS = "ch39-cyclic-serre-family-characters-and-ckm"
SOURCE_HASHES = {
    f"{CIRCLE}.py": "8cb35d77c30538e9d669175c0cad98fbacf192078d43cf76e7b6afe8c70fb957",
    f"{CIRCLE}.md": "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    f"{GEOMETRY}.py": "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    f"{SERRE}.py": "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    f"{CHARACTERS}.py": "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
    f"{CHARACTERS}.md": "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
}


def load_source(name, sources):
    path = HERE / f"{name}.py"
    namespace = {"__name__": name, "__file__": str(path)}
    # The public geometry and interval routines guard their checks with assertions.
    exec(compile(sources[path.name], str(path), "exec", optimize=0), namespace)
    return namespace


def main():
    ctx.threads, ctx.prec = 1, 192
    sources = {}
    for name, expected in SOURCE_HASHES.items():
        sources[name] = (HERE / name).read_bytes()
        if sha256(sources[name]).hexdigest() != expected:
            raise ValueError(f"Source SHA-256 mismatch: {name}")
    print(f"verified {len(sources)} source SHA-256 digests")

    serre = load_source(SERRE, sources)
    characters = load_source(CHARACTERS, sources)
    tangent, canonical, _, fiber_powers = characters["check_geometry"]()
    weights, = characters["lefschetz"](tangent, fiber_powers, 2, 0)
    if (weights, canonical) != ({0, 1, 3, 4}, 1):
        raise ValueError("Unexpected origin-normalized square or canonical weights")
    if {(weight + 2) % 5 for weight in weights} != {0, 1, 2, 3}:
        raise ValueError("Unexpected square weights after twisting")
    print("origin-normalized square weights 0,1,3,4; invariant projection uses weight 3")

    circle = load_source(CIRCLE, sources)
    geometry = load_source(GEOMETRY, sources)
    x, y, steps, _ = geometry["marked_geometry"](serre)
    omega = [[acb(x[i, j], y[i, j]) for j in range(2)] for i in range(2)]
    if not all(abs(entry) < 2 for row in omega for entry in row):
        raise ValueError("Period matrix entries exceed the derivative bound")
    pairs = [tuple(a + b for a, b in zip(left, right, strict=True))
             for left, right in zip(steps, steps[1:] + steps[:1], strict=True)]
    if any(gcd(*(a - b for a, b in zip(left, right, strict=True))) != 1
           for left, right in combinations(pairs, 2)):
        raise ValueError("An adjacent-pair orbit difference is not primitive")
    if pairs[0] != (1, 1, 0, 0) or any(not any(abs(c) == 1 for c in row[2:]) for row in pairs[1:]):
        raise ValueError("The marked subtorus does not recover the first point")
    marked = [((a, b), (c - d, d)) for a, b, c, d in pairs]
    if marked != [((1, 1), (0, 0)), ((0, 1), (1, 0)), ((0, 0), (0, 1)),
                  ((-1, -1), (-1, 0)), ((0, -1), (0, -1))]:
        raise ValueError("Unexpected signed symplectic coordinates")
    print("cyclic adjacent-pair directions", marked)

    tail = circle["tail_bound"]()
    print("uniform tail for each line and derivatives 0, 1, 2:", tail.str(12))
    theta_line = circle["ThetaLine"]
    lines = [theta_line(omega, 2, (0, 0), (0, 0), (0, 0), (0, 0), p, q, tail)
             for p, q in marked]
    zeta = acb(0, 2 * arb.pi() / 5).exp()
    coefficients = [zeta**((-2 * j) % 5) for j in range(5)]

    def real_g(t, derivative):
        return sum(coefficient * line.evaluate(t, derivative)
                   for coefficient, line in zip(coefficients, lines, strict=True)).real

    scale = arb(39) / 10

    def gap(t, derivative):
        correction = 2 * scale * t if derivative else scale * t**2
        return (real_g(t, derivative) - correction,)

    cover_positive = circle["cover_positive"]
    print("Re g'' - 20:")
    cover_positive(lambda t, d: (real_g(t, d) - 20,), Fraction(0), Fraction(1, 32), derivative=2)
    print("Re g - (39/10) u^2:")
    cover_positive(gap, Fraction(1, 32), Fraction(1, 2))
    half_value = real_g(arb(1) / 2, 0)
    if not arb("0.986962378") < half_value < arb("0.986962380"):
        raise ValueError(f"Unexpected half-period value: {half_value}")
    print("Re g(1/2):", half_value.str(23))
    print("Certified Re g(u) > (39/10) dist(u, Z)^2 for all real noninteger u.")

    # cos(theta_D) = numerator / 867 and sin(theta_D) = factor*sqrt(squareclass) / 867.
    numerators = (745, 505, 465)
    factors = (2, 14, 6)
    prime_factors = ((2, 13, 31, 61), (2, 7, 181), (2, 3, 37, 67))
    for numerator, factor, primes in zip(numerators, factors, prime_factors, strict=True):
        squareclass = 1
        for prime in primes:
            if prime < 2 or any(prime % divisor == 0 for divisor in range(2, prime)):
                raise ValueError(f"Expected a prime factor, got {prime}")
            squareclass *= prime
        if numerator**2 + factor**2 * squareclass != 867**2 or 2 * numerator % 867 == 0:
            raise ValueError("Clock phase fails the norm or nonintegral trace check")
    odd_primes = [set(primes) - {2} for primes in prime_factors]
    if any(not left.isdisjoint(right) for left, right in combinations(odd_primes, 2)):
        raise ValueError("Odd prime factors do not certify independent squareclasses")
    print("three clock phases: unit norm, nonintegral traces, independent quadratic squareclasses")


if __name__ == "__main__":
    main()
