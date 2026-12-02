"""Integer checks of the fixed-axis Pell approximation for primitive spins."""

from itertools import product
from math import gcd, isqrt


def pell_unit(a):
    root = isqrt(a)
    assert root**2 < a
    offset, divisor, coefficient = 0, 1, root
    prev_num, num, prev_den, den = 1, root, 0, 1
    while num * num - a * den * den != 1:
        offset = divisor * coefficient - offset
        divisor = (a - offset * offset) // divisor
        coefficient = (root + offset) // divisor
        prev_num, num = num, coefficient * num + prev_num
        prev_den, den = den, coefficient * den + prev_den
    return num, den


def native_norm(n):
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            if divisor % 4 == 3:
                return False
            while n % divisor == 0:
                n //= divisor
        divisor += 1
    return n % 4 != 3


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def orbit(target, ticks):
    scalar, *axis = target
    norm = dot(target, target)
    a = norm - 1
    unit_x, unit_y = pell_unit(a)
    p = 1 + 2 * a * unit_y**2
    v = 2 * unit_x * unit_y
    assert p * p - a * v * v == 1
    n, y = 0, 1
    for _ in range(ticks):
        old_n = n
        n, y = p * n + ((p - 1) // a) * scalar + v * y, v * (a * n + scalar) + p * y
        assert n > old_n and y * y == a * n * n + 2 * scalar * n + 1
        spin = (1 + scalar * n, *(n * x for x in axis))
        height_sq = dot(spin, spin)
        assert height_sq == n * n + y * y and gcd(n, y) == 1
        assert height_sq * norm - dot(spin, target)**2 == dot(axis, axis)
        yield height_sq


def canonical(q):
    return gcd(*q) == 1 and next(x for x in q if x) > 0


if __name__ == "__main__":
    targets = 0
    ticks = 0
    largest = 0
    for q in product(range(-5, 6), repeat=4):
        norm = dot(q, q)
        if not 1 <= norm <= 40 or not canonical(q) or native_norm(norm):
            continue
        targets += 1
        for height_sq in orbit(q, 5):
            ticks += 1
            largest = max(largest, height_sq.bit_length())
    assert next(orbit((1, 1, 1, 0), 1)) == 1241
    print(f"{targets} missing targets, {ticks} fixed-axis approximants, largest squared norm {largest} bits")
