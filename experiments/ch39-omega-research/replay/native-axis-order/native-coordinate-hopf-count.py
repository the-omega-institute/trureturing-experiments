"""Count native rotations and distinct oriented readings of their first coordinate axis."""

from collections import Counter
from itertools import product
from math import gcd, isqrt


def arithmetic_shells(limit):
    """Return multiplicities indexed by squared primitive Euclidean spin height."""
    phi = list(range(limit + 1))
    native = [True] * (limit + 1)
    for prime in range(2, limit + 1):
        if phi[prime] != prime:
            continue
        for multiple in range(prime, limit + 1, prime):
            phi[multiple] -= phi[multiple] // prime
            if prime % 4 == 3:
                native[multiple] = False

    # Jacobi counts signed ordered quadruples, including imprimitive ones.
    primitive = [0] * (limit + 1)
    for divisor in range(1, limit + 1):
        if divisor % 4:
            for norm in range(divisor, limit + 1, divisor):
                primitive[norm] += 8 * divisor
    for norm in range(1, limit + 1):
        for scale in range(2, isqrt(limit // norm) + 1):
            primitive[norm * scale * scale] -= primitive[norm]

    rotations = [0] * (limit + 1)
    directions = [0] * (limit + 1)
    for norm in range(1, limit + 1):
        if not native[norm]:
            continue
        assert primitive[norm] % 2 == 0
        rotations[norm] = primitive[norm] // 2
        if norm % 2:
            directions[norm] += 2 * phi[norm]
            if 2 * norm <= limit:
                directions[2 * norm] += 4 * phi[norm]
    return rotations, directions


def direct_shells(height):
    """Enumerate integer quaternions, identifying q and -q, and reduce q i q⁻¹."""
    limit = height * height
    coprime_square_sums = {
        a*a + b*b for a in range(height + 1) for b in range(height + 1)
        if gcd(a, b) == 1
    }
    # Ramification at two allows every power of two in a native norm.
    native_norms = set()
    for odd_norm in coprime_square_sums:
        if odd_norm % 2:
            norm = odd_norm
            while norm <= limit:
                native_norms.add(norm)
                norm *= 2
    rotations = [0] * (limit + 1)
    fibers = {}
    for q in product(range(-height, height + 1), repeat=4):
        n = sum(x*x for x in q)
        if n > limit or gcd(*q) != 1 or next(x for x in q if x) < 0:
            continue
        a, b, c, d = q
        numerator = (a*a + b*b - c*c - d*d, 2*(b*c + a*d), 2*(b*d - a*c))
        common = gcd(n, *numerator)
        reading = tuple(x // common for x in numerator) + (n // common,)
        x, y, z, denominator = reading
        assert x*x + y*y + z*z == denominator*denominator
        is_native = n in native_norms
        if is_native:
            rotations[n] += 1
        minimum, first_membership = fibers.get(reading, (n, is_native))
        assert is_native == first_membership and is_native == (denominator in native_norms)
        fibers[reading] = min(n, minimum), is_native

    direction_counts = Counter()
    for (x, _, _, denominator), (minimum, is_native) in fibers.items():
        assert minimum == (denominator if x % 2 else 2 * denominator)
        if is_native:
            direction_counts[minimum] += 1
    return rotations, [direction_counts[n] for n in range(limit + 1)]


def main():
    heights = (1, 2, 5, 10, 25, 100)
    rotations, directions = arithmetic_shells(heights[-1] ** 2)
    bound = 10
    exact_rotations, exact_directions = direct_shells(bound)
    assert rotations[:bound**2 + 1] == exact_rotations
    assert directions[:bound**2 + 1] == exact_directions
    print(f"Direct quaternion and Hopf checks through squared height {bound**2}")
    print("height rotations oriented_directions")
    for height in heights:
        stop = height**2 + 1
        print(height, sum(rotations[:stop]), sum(directions[:stop]))


if __name__ == "__main__":
    main()
