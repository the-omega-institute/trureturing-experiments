#!/usr/bin/env python3
"""Exact Chern-root, integer-image, intersection-form and center checks."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product


RANKS = (6, 2, 3, 3, 1)
CHARGES = (1, -3, -4, 2, 6)
TARGET = tuple(3 * rank for rank in RANKS)


def add(*vectors):
    return tuple(sum(terms) for terms in zip(*vectors, strict=True))


def scale(factor, vector):
    return tuple(factor * term for term in vector)


def check_chern_roots():
    x, d, v1, v2, w1 = tuple(
        tuple(int(i == j) for i in range(5)) for j in range(5)
    )
    v = (v1, v2, scale(-1, add(x, v1, v2)))
    w = (w1, add(x, scale(-1, w1)))
    roots = (
        tuple(add(color, weak) for color, weak in product(v, w)),
        tuple(scale(-1, root) for root in w),
        tuple(add(*pair) for pair in combinations(v, 2)),
        tuple(scale(-1, root) for root in v),
        (add(*w),),
    )
    assert tuple(map(len, roots)) == RANKS

    def square(form):
        return tuple(
            form[i] * form[j] * (1 if i == j else 2)
            for i, j in combinations_with_replacement(range(5), 2)
        )

    def second_chern(bundle):
        pair_terms = add(
            square(add(*bundle)), *(scale(-1, square(root)) for root in bundle)
        )
        return scale(Fraction(1, 2), pair_terms)

    x_squared = square(x)
    mixed_terms = add(square(add(d, x)), scale(-1, square(d)), scale(-1, x_squared))
    dx = scale(Fraction(1, 2), mixed_terms)
    ch2_coefficients = ((3, -2, -3), (1, 0, -1), (2, -1, 0), (1, -1, 0), (1, 0, 0))
    c1_coefficients = (1, -1, -2, 1, 1)
    d_half = scale(Fraction(1, 2), d)
    c2_v, c2_w = second_chern(v), second_chern(w)
    for rank, bundle, (a, b, c), charge, c1 in zip(
        RANKS, roots, ch2_coefficients, CHARGES, c1_coefficients, strict=True
    ):
        assert add(*bundle) == scale(c1, x)
        assert charge * rank == 6 * c1
        # Remove the rank times d^2/8, which is already included in the untwisted index.
        adjusted_ch2 = add(
            scale(Fraction(1, 2), add(*(square(add(root, d_half)) for root in bundle))),
            scale(Fraction(-rank, 8), square(d)),
        )
        assert adjusted_ch2 == add(
            scale(Fraction(a, 2), x_squared), scale(b, c2_v), scale(c, c2_w),
            scale(Fraction(c1, 2), dx),
        )


def indices(g, a, pairing, b, c):
    assert (a - pairing) % 2 == 0
    return (
        6 * g + (3 * a + pairing) // 2 - 2 * b - 3 * c,
        2 * g + (a - pairing) // 2 - c,
        3 * g + a - pairing - b,
        3 * g + (a + pairing) // 2 - b,
        g + (a + pairing) // 2,
    )


def invert(values):
    q, lepton, up, down, electron = values
    weighted = sum(charge * index for charge, index in zip(CHARGES, values, strict=True))
    pairing = Fraction(weighted, 10)
    g = electron - up + down - 2 * pairing
    a = 2 * (electron - g) - pairing
    b = 2 * g + electron - down
    c = g + electron - pairing - lepton
    return g, a, pairing, b, c


def check_integer_inverse():
    # D has first coefficient 1. The first four vectors span its kernel,
    # and the last permits every D divisible by ten.
    basis = (
        (3, 1, 0, 0, 0), (4, 0, 1, 0, 0), (-2, 0, 0, 1, 0),
        (-6, 0, 0, 0, 1), (10, 0, 0, 0, 0),
    )
    for vector in basis:
        g, a, pairing, b, c = invert(vector)
        assert all(term.denominator == 1 for term in (g, a, pairing, b, c))
        assert (a - pairing) % 2 == 0
        assert indices(g, a, pairing, b, c) == vector
    for vector in (
        (1, 0, 0, 0, 0), (0, 2, 0, 0, 0), (0, 1, 1, 0, 0),
        (0, 0, 0, 1, 0), (0, 0, 0, 0, 1),
    ):
        assert invert(indices(*vector)) == vector
    assert invert((1, 0, 0, 0, 0))[2] == Fraction(1, 10)
    assert invert((9, 5, 6, 9, 0))[2] == Fraction(-6, 5)
    assert invert(TARGET) == (3, 0, 0, 0, 0)


def intersection(hyperbolic, signs, left, right):
    split = 2 * hyperbolic
    assert len(left) == len(right) == split + len(signs)
    return sum(left[i] * right[i + 1] + left[i + 1] * right[i]
               for i in range(0, split, 2)) + sum(
        sign * u * v for sign, u, v in zip(signs, left[split:], right[split:], strict=True)
    )


def evaluate(hyperbolic, signs, x, d):
    split = 2 * hyperbolic
    assert len(x) == len(d) == split + len(signs)
    assert all(coordinate % 2 == 0 for coordinate in d[:split])
    assert all(coordinate % 2 == 1 for coordinate in d[split:])
    a = intersection(hyperbolic, signs, x, x)
    pairing = intersection(hyperbolic, signs, x, d)
    square = intersection(hyperbolic, signs, d, d)
    signature = sum(signs)
    assert (square - signature) % 8 == 0
    return (square - signature) // 8, a, pairing


def check_examples():
    for k in (-5, -1, 1, 3):
        # S^2 x S^2 # 24(-CP^2), with one characteristic isotropic x for all odd k.
        x = (2, 6) + (1,) * 24
        assert evaluate(1, (-1,) * 24, x, scale(k, x)) == (3, 0, 0)
        assert indices(*evaluate(1, (-1,) * 24, x, scale(k, x)), 0, 0) == TARGET

    # T^4. The second hyperbolic plane supplies an isotropic gauge class.
    x = (0, 0, 1, 0, 0, 0)
    d = (2, 6, 0, 0, 0, 0)
    assert indices(*evaluate(3, (), x, d), 0, 0) == TARGET
    assert indices(*evaluate(3, (), x, (0,) * 6), 0, 0) == (0,) * 5
    for k in (-2, 0, 2):
        assert evaluate(3, (), x, scale(k, x)) == (0, 0, 0)
    for k in (-1, 1):
        even_x = scale(2, x)
        assert evaluate(3, (), even_x, scale(k, even_x)) == (0, 0, 0)

    # Realizations across the three unrestricted integer images.
    for g, a, pairing in product(range(-2, 3), range(-3, 4), range(-3, 4)):
        if (a - pairing) % 2:
            continue
        parity = a % 2
        signs = (1,) + ((1 if g >= 0 else -1),) * abs(g)
        x = (1, (a - parity) // 2, parity) + (0,) * abs(g)
        d = (0, pairing - parity, 1) + (3,) * abs(g)
        assert evaluate(1, signs, x, d) == (g, a, pairing)
        if parity == 0:
            x = (1, a // 2, 0, 0, 0, 0)
            d = (0, pairing, 2, 2 * g, 0, 0)
            assert evaluate(3, (), x, d) == (g, a, pairing)

    for k, a, g in product((-5, -1, 1, 3), range(-3, 4), range(-2, 3)):
        correction = g - ((k * k - 1) // 8) * a
        sign = 1 if correction >= 0 else -1
        # Each correction block is a hyperbolic plane and eight diagonal lines.
        signs = ((1 if a >= 0 else -1),) * abs(a) + (-sign,) * (8 * abs(correction))
        x = (2, 2 * sign) * abs(correction) + (1,) * len(signs)
        assert evaluate(abs(correction), signs, x, scale(k, x)) == (g, a, k * a)

    # Even k on T^4; k=2m uses any x, odd k requires x=2y.
    for k, half_square in product(range(-3, 4), range(-3, 4)):
        x = (1, half_square, 0, 0, 0, 0)
        if k % 2:
            x = scale(2, x)
        a = (8 if k % 2 else 2) * half_square
        assert evaluate(3, (), x, scale(k, x)) == (k * k * a // 8, a, k * a)

    # S^2 x S^2 with oriented K3 summands contributes any even spin index.
    # The gauge and determinant classes vanish on the K3 summands.
    for m, half_square, signed_k3_count in product(range(-3, 4), repeat=3):
        x = (1, half_square)
        k = 2 * m
        base_g, a, pairing = evaluate(1, (), x, scale(k, x))
        signature = -16 * signed_k3_count
        d_square = intersection(1, (), scale(k, x), scale(k, x))
        g = (d_square - signature) // 8
        assert g == base_g + 2 * signed_k3_count
        assert (a, pairing) == (2 * half_square, k * a)
        assert g - m * m * a // 2 == 2 * signed_k3_count


def check_center():
    color, weak = -2, 3
    powers = (color + weak, -weak, 2 * color, -color, 2 * weak)
    assert powers == CHARGES
    # Q and d^c differ by one unit of central weight.
    assert powers[3] - powers[0] == 1
    assert tuple((-1 if power % 2 else 1) for power in powers) == (-1, -1, 1, 1, 1)
    for k in range(-3, 4):
        # Descent requires a trivial exponent modulo 6 on the cover's kernel.
        determinant_power = 2 * weak * k
        spinor_power = determinant_power // 2
        assert (spinor_power % 6 == 0) == (k % 2 == 0)
        assert (powers[3] + spinor_power) - (powers[0] + spinor_power) == 1
        shifted_powers = tuple(power + spinor_power for power in powers)
        assert sum(rank * power for rank, power in zip(RANKS, shifted_powers, strict=True)) == 45 * k
    assert tuple(power + 3 for power in powers) == (4, 0, -1, 5, 9)


if __name__ == "__main__":
    check_chern_roots()
    check_integer_inverse()
    check_examples()
    check_center()
    print(f"Chern roots, integer inverse, intersection forms and center checks passed. Target={TARGET}")
