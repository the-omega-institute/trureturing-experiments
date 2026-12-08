#!/usr/bin/env python3
"""Verify the Gaussian square-divisor extraction for the opposite forms."""

from itertools import product
from math import gcd, isqrt


def primes_through(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            first = p * p
            sieve[first : limit + 1 : p] = bytes(1 + (limit - first) // p)
    return [p for p in range(2, limit + 1) if sieve[p]]


def good_square_part(value, exceptional, primes):
    part = 1
    for p in primes:
        if p * p > value:
            break
        exponent = 0
        while value % p == 0:
            value //= p
            exponent += 1
        if exponent >= 2 and exceptional % p:
            assert p % 4 == 1
            part *= p ** (exponent // 2)
    return part


def has_gaussian_square(real, imaginary, part):
    for a in range(-isqrt(part), isqrt(part) + 1):
        b = isqrt(part - a * a)
        if a * a + b * b != part:
            continue
        for signed_b in {b, -b}:
            square_real = a * a - signed_b * signed_b
            square_imaginary = 2 * a * signed_b
            divisor_norm = part * part
            if ((real * square_real + imaginary * square_imaginary) % divisor_norm == 0
                and (imaginary * square_real - real * square_imaginary) % divisor_norm == 0):
                return True
    return False


if __name__ == "__main__":
    height = 20
    forms = [(410, 187, 84), (85, 44, 33), (138925, 108086, 100848)]
    primes = primes_through(height * max(e + c + d for e, c, d in forms))
    cases = 0
    nontrivial = 0
    for (e, c, d), (x, y), orientation in product(
        forms, product(range(-height, height + 1), repeat=2), (0, 1)
    ):
        if gcd(x, y) != 1:
            continue
        if orientation:
            real, imaginary = e * y + c * x, d * x
        else:
            real, imaginary = e * x - c * y, -d * y
        value = real * real + imaginary * imaginary
        part = good_square_part(value, 2 * e * d, primes)
        assert has_gaussian_square(real, imaginary, part)
        assert part * part <= value
        cases += 1
        nontrivial += part > 1
    print(f"Verified {cases} opposite control pairs, including {nontrivial} nontrivial good square parts.")
