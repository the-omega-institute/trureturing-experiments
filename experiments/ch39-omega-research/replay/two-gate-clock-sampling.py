"""Recover spherical clock fields and integrate them on the two norm-five gate layers.

Run with Python 3.9 or newer. Ranks use a prime field, orbit probabilities and
spherical moments use exact fractions. The final decimal applies the fixed-frequency
Landau formula in the book to the computed distribution of axial frequencies.
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import log, pi, prod, sqrt

PRIME = 65537
REPRESENTATIVES = [(25, 0, 0), (15, 20, 0), (7, 24, 0), (12, 15, 16), (9, 12, 20)]


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def next_layer(points):
    """Coordinates are integer numerators; the denominator increases by five."""
    result = {tuple(5 * v for v in point) for point in points}
    for point in points:
        for axis in range(3):
            j, k = (axis + 1) % 3, (axis + 2) % 3
            for sign in (-1, 1):
                rotated = list(point)
                rotated[axis] *= 5
                rotated[j] = -3 * point[j] - 4 * sign * point[k]
                rotated[k] = 4 * sign * point[j] - 3 * point[k]
                result.add(tuple(rotated))
    return result


def orbit(point):
    return {tuple(v * sign for v, sign in zip(order, signs))
            for order in permutations(point) for signs in product((-1, 1), repeat=3)}


def field_rank(points, degree):
    """Reduce z^2 by the sphere relation, then row-reduce the evaluations modulo PRIME.

    Each basis column is multiplied by its common coordinate denominator to
    its own degree. These column scalings are invertible modulo PRIME.
    """
    basis = [(i, total-i-k, k) for total in range(degree + 1)
             for k in range(min(total, 1) + 1) for i in range(total - k + 1)]
    pivots = {}
    for x, y, z in sorted(points):
        row = [x**i * y**j * z**k % PRIME for i, j, k in basis]
        for j, value in enumerate(row):
            if value == 0:
                continue
            if j not in pivots:
                inverse = pow(value, -1, PRIME)
                pivots[j] = [entry * inverse % PRIME for entry in row]
                break
            pivot = pivots[j]
            for i in range(j, len(row)):
                row[i] = (row[i] - value * pivot[i]) % PRIME
    return len(pivots), len(basis)


def invisible_ninth(point):
    x, y, z = point
    X, Y, Z = x*x, y*y, z*z
    return x*y*z * (9974016 - 56250000*(X*Y + Y*Z + Z*X) + 244140625*X*Y*Z)


def recoverability(layers):
    for points, degree, expected in zip(layers, (1, 2, 8), (6, 30, 150)):
        check(len(points) == expected, "unexpected number of gate sites")
        r, n = field_rank(points, degree)
        check(r == n, "the interpolation matrix lacks full column rank")
        print(f"{len(points)} sites: full rank {r}/{n} through degree {degree}")
    check(all(x*y == 0 for x, y, z in layers[0]), "xy must vanish on the six axes")
    check(all(x*y*z == 0 for x, y, z in layers[1]), "xyz must vanish at depth one")
    points = layers[2]
    rank, columns = field_rank(points, 9)
    check((rank, columns) == (99, 100), "the degree-nine lower rank certificate failed")
    check(all(invisible_ninth(tuple(Fraction(v, 25) for v in p)) == 0 for p in points),
          "the degree-nine polynomial is visible on a gate site")
    witness = (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3))
    check(sum(v*v for v in witness) == 1 and invisible_ninth(witness) != 0,
          "the null polynomial must be nonzero somewhere on the sphere")
    print("degree nine: rank 99/100, one invisible field, value at (1,2,2)/3",
          invisible_ninth(witness))


def solve(matrix, target):
    """Gauss–Jordan elimination over the rationals, returning weights and determinant."""
    rows = [list(row) + [b] for row, b in zip(matrix, target)]
    determinant = Fraction(1)
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            determinant = -determinant
        scale = rows[j][j]
        determinant *= scale
        rows[j] = [v/scale for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [v - row[j]*w for v, w in zip(row, rows[j])]
    return [row[-1] for row in rows], determinant


def area_moment(a, b, c):
    """Mean of x^(2a) y^(2b) z^(2c) under normalized spherical area."""
    return Fraction(prod(prod(range(1, 2*h, 2)) for h in (a, b, c)),
                    prod(range(1, 2*(a+b+c) + 2, 2)))


def cubature(orbits):
    columns = []
    for point in REPRESENTATIVES:
        x, y, z = [Fraction(v, 25)**2 for v in point]
        p, q = x*y + y*z + z*x, x*y*z
        columns.append((Fraction(1), p, q, p*p, p*q))
    target = [Fraction(1, v) for v in (1, 5, 105, 21, 385)]
    weights, determinant = solve(list(zip(*columns)), target)
    modular_det = determinant.numerator * pow(determinant.denominator, -1, PRIME) % PRIME
    check(modular_det == 37004 and all(w > 0 for w in weights) and sum(weights) == 1,
          "the orbit weight certificate failed")
    # Sign symmetry kills every monomial with an odd exponent. Test all remaining
    # coordinate monomials through degree eleven, independently of the five fitted rows.
    def moment(a, b, c):
        total = Fraction(0)
        for group, weight in zip(orbits, weights):
            values = sum(x**(2*a) * y**(2*b) * z**(2*c) for x, y, z in group)
            total += weight * Fraction(values, len(group) * 25**(2*(a+b+c)))
        return total
    for total in range(6):
        for a in range(total + 1):
            for b in range(total - a + 1):
                c = total - a - b
                check(moment(a,b,c) == area_moment(a,b,c), "an even spherical moment differs")
    gap = moment(2,2,2) - area_moment(2,2,2)
    check(gap == Fraction(11681279, 1221923828125), "degree-twelve witness differs")
    print("orbit sizes", *(len(group) for group in orbits))
    print("positive orbit masses", *weights)
    print("exact through degree 11; degree-12 q^2 excess", gap)
    return weights


def prime_base(n):
    """Return the prime underlying a prime power, or None for a mixed integer."""
    p = 2
    while p*p <= n and n % p:
        p += 1
    if n % p:
        return n
    while n % p == 0:
        n //= p
    return p if n == 1 else None


def fixed_frequency(orbits, weights):
    bins = Counter()
    for group, weight in zip(orbits, weights):
        for x, _, _ in group:
            bins[abs(x)] += weight / len(group)
    check(sorted(bins) == [0, 7, 9, 12, 15, 16, 20, 24, 25] and sum(bins.values()) == 1,
          "the axial frequency distribution differs")
    check(bins[0] == Fraction(128635798163, 695280402432), "the equator mass differs")
    print("equator mass", bins[0])
    # This evaluates the limiting formula after subtraction of the equatorial term.
    for m in (2, 6):
        p = prime_base(m)
        response = 0.0 if p is None else -log(p) * sum(
            float(bins[k])/sqrt(m**k) for k in bins if k > 0) / (2*pi)
        print(f"m={m}, residual {response:.12f}")
        if m == 2:
            check(-0.001934025 < response < -0.001934024, "prime frequency differs")
        else:
            check(p is None and response == 0, "mixed frequency must vanish")


def main():
    axes = orbit((1, 0, 0))
    once = next_layer(axes)
    twice = next_layer(once)
    orbits = [orbit(p) for p in REPRESENTATIVES]
    check(set().union(*orbits) == twice and sum(map(len, orbits)) == len(twice),
          "the five disjoint orbits must be exactly the reachable points")
    recoverability((axes, once, twice))
    fixed_frequency(orbits, cubature(orbits))


if __name__ == "__main__":
    main()
