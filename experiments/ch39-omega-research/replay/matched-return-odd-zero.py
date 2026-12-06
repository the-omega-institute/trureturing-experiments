"""Certify the gate rows and radii for the two actual-body equal-clock returns."""

from fractions import Fraction
from itertools import product

from flint import acb, arb, ctx


def hamilton(left, right):
    a, x, y, z = left
    b, p, q, r = right
    return (
        a * b - x * p - y * q - z * r,
        a * p + b * x + y * r - z * q,
        a * q + b * y + z * p - x * r,
        a * r + b * z + x * q - y * p,
    )


def odd_trace_row(zero, logs):
    phases = [(zero.imag * log_prime).cos() for log_prime in logs]
    assert all(not value.contains(0) for value in phases)
    signs = [1 if value > 0 else -1 for value in phases]
    a, b, c, d = [(1, *signs[k:k + 3]) for k in (0, 3, 6, 9)]
    # Each factor is represented at denominator 2, each product at denominator 4.
    left, right = hamilton(c, a), hamilton(d, b)
    return tuple(
        Fraction(-(left[0] * right_axis + right[0] * left_axis), 4)
        for left_axis, right_axis in zip(left[1:], right[1:])
    )


def collision_radii(tilt, latitude, scalar, spin_length):
    horizontal = spin_length * (tilt.cos() - (latitude - tilt).cos())
    vertical = spin_length * ((latitude - tilt).sin() - tilt.sin())
    return (
        scalar * horizontal / arb(2).sqrt(),
        scalar * vertical / 2,
        scalar * vertical,
        scalar * (vertical + horizontal),
        2 * scalar * vertical,
    )


def main():
    ctx.prec = 160
    logs = [arb(prime).log() for prime in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    first = {}
    for index, zero in enumerate(acb.zeta_zeros(1, 142), 1):
        row = tuple(value / 2 for value in odd_trace_row(zero, logs))
        first.setdefault(max(row, tuple(-value for value in row)), index)
    assert first == {
        (0, 1, 0): 1, (1, 0, 0): 2, (0, 0, 0): 3, (1, 1, 0): 4,
        (1, 1, -1): 5, (0, 0, 1): 7, (1, -1, -1): 12, (0, 2, 0): 13,
        (1, 1, 1): 18, (1, -1, 1): 19, (2, 0, 0): 22, (0, 1, 1): 33,
        (1, -1, 0): 55, (0, 1, -1): 60, (1, 0, 1): 110, (0, 0, 2): 142,
    }
    trigrams = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    products = {hamilton(a, b) for a, b in product(trigrams, repeat=2)}
    native_rows = {
        tuple(Fraction(-(a[0] * y + b[0] * x), 8) for x, y in zip(a[1:], b[1:]))
        for a, b in product(products, repeat=2)
    }
    assert all(max(map(abs, row)) <= 2 for row in native_rows)
    assert all(
        (abs(z) <= 1 and max(abs(x), abs(y)) <= 1) or (x == y == 0 and abs(z) == 2)
        for x, y, z in native_rows if z != 0
    )

    scalar = (arb(405000) / 405317).sqrt()
    spin_length = (arb(317) / 405317).sqrt()
    latitude = ((arb(405317) / 30313442).sqrt()).asin()
    tangent = (latitude / 2).tan()
    assert 0 < tangent < 1 / (2 * arb(2).sqrt())
    assert tangent < 1 / arb(2).sqrt()
    assert latitude.sin() < arb(2).sqrt() * (1 + latitude.cos())

    print("Prefix intervals: 2–4, 5–6, 7–18, 19–141, from 142")
    for angle in (0, 3):
        tilt = angle * arb.pi() / 180
        assert tilt < latitude / 2
        radii = collision_radii(tilt, latitude, scalar, spin_length)
        assert 0 < radii[0] < radii[1] < radii[2] < radii[3] < radii[4]
        print(f"{angle} degrees: {radii}")


if __name__ == "__main__":
    main()
