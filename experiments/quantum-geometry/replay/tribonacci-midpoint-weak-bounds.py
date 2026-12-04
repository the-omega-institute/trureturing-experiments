#!/usr/bin/env python3
"""Rational lower and upper bounds for the physical weak-modulation entropy coefficient."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, isqrt


_LOWER_IMAGES = ("ABACABABACABA", "ABACABACABA", "ABACABA")
_LOWER_LETTERS = "ABC"
_LOWER_ROW_GRID = 10**7
_LOWER_QUAD_GRID = 10**12
_LOWER_RECTANGLES = tuple(
    (left, right)
    for left in range(1, 4)
    for right in range(5, 8)
    if (left, right) != (3, 5)
)


def _lower_words():
    def image(word):
        return "".join(_LOWER_IMAGES[_LOWER_LETTERS.index(letter)] for letter in word)

    def factors(word):
        return {word[start:start + 9] for start in range(len(word) - 8)}

    words = factors(image(_LOWER_IMAGES[0]))
    assert len(words) == 19
    assert all(factors(image(tile)) == words for tile in _LOWER_IMAGES)
    assert set().union(*(factors(image(word)) for word in words)) == words
    return sorted(words)


def _lower_round_down(value):
    return Fraction(value * _LOWER_ROW_GRID // 1, _LOWER_ROW_GRID)


def _lower_round_up(value):
    return -_lower_round_down(-value)


@lru_cache(maxsize=None)
def _lower_exp_bounds(arg):
    if arg < 0:
        lo, hi = _lower_exp_bounds(-arg)
        return _lower_round_down(1 / hi), _lower_round_up(1 / lo)

    # Scale to [0,1] and enclose the positive Taylor tail by a geometric sum.
    pieces = int(arg) + 1
    scaled = arg / pieces
    partial = sum(scaled**power / factorial(power) for power in range(13))
    tail = scaled**13 / (factorial(13) * (1 - scaled / 14))
    return _lower_round_down(partial**pieces), _lower_round_up((partial + tail)**pieces)


def _lower_recurrence_row(image, v, ray):
    value = ray[0]
    amplitude_squared = Fraction(1)
    for letter in image[1::2]:
        if letter == "C":
            amplitude_squared *= v
        value += amplitude_squared * (ray[_LOWER_LETTERS.index(letter)] + ray[0])
    return value


def _lower_perron_bounds(x_lo, x_hi):
    v_lo = _lower_exp_bounds(-4 * x_hi)[0]
    v_hi = _lower_exp_bounds(-4 * x_lo)[1]
    half = Fraction(1, 2)
    bounds = [(half, Fraction(1)), (half, Fraction(1)), (half, half)]
    for _ in range(12):
        corners = list(product(*bounds))
        denominator_lo = [2 * _lower_recurrence_row(_LOWER_IMAGES[2], v_lo, ray)
                          for ray in corners]
        denominator_hi = [2 * _lower_recurrence_row(_LOWER_IMAGES[2], v_hi, ray)
                          for ray in corners]
        next_bounds = []
        for image, (lo, hi) in zip(_LOWER_IMAGES[:2], bounds[:2]):
            row_lo = min(_lower_recurrence_row(image, v_lo, ray) / den
                         for ray, den in zip(corners, denominator_hi))
            row_hi = max(_lower_recurrence_row(image, v_hi, ray) / den
                         for ray, den in zip(corners, denominator_lo))
            next_bounds.append((max(lo, _lower_round_down(row_lo)),
                                min(hi, _lower_round_up(row_hi))))
        bounds = next_bounds + [(half, half)]
        assert all(0 < lo <= hi for lo, hi in bounds)
    return dict(zip(_LOWER_LETTERS, bounds))


def _lower_parity_bounds(word, x_lo, x_hi, perron):
    seeds = [0]
    for letter in word:
        seeds.append(int(letter != "C") - seeds[-1])
    signed = [(-1)**index * seed for index, seed in enumerate(seeds)]
    shift = Fraction(-min(signed) - max(signed), 2)
    weights = []
    for index, seed in enumerate(seeds):
        exponent = seed + (-1)**index * shift
        lo, hi = sorted((4 * x_lo * exponent, 4 * x_hi * exponent))
        weights.append((_lower_exp_bounds(lo)[0], _lower_exp_bounds(hi)[1]))
    masses = []
    for index, letter in enumerate(word):
        tile = []
        for parity in range(2):
            weight = weights[index + (parity != index % 2)]
            tile.append(tuple(seed * ray for seed, ray in zip(weight, perron[letter])))
        masses.append(tile)
    return masses


def _lower_integral_numerator(left_mass, right_mass, total_mass):
    """Return the numerator of a lower integral with denominator 128 * H."""
    grid = _LOWER_QUAD_GRID
    left = left_mass * grid // 1
    right = right_mass * grid // 1
    # At the right endpoint of each panel the decay gains exp(-S / 256).
    step_exponent = total_mass / 256
    taylor = sum((-step_exponent)**power / factorial(power) for power in range(6))
    decay_step = taylor * grid // 1
    assert 0 < decay_step <= grid and left > 0 and right > 0

    # Use right endpoints for decay and left endpoints for the rising factors.
    decay = grid
    integral = 0
    for panel in range(256):
        decay = decay * decay_step // grid
        left_factor = min(grid, left * panel // 128)
        right_factor = min(grid, right * panel // 128)
        integral += decay * left_factor * right_factor // grid**2
    return integral


def _lower_word_sum(masses):
    # Prefix sums of lower parity masses and upper total mass.
    parity = [[Fraction(0)] for _ in range(2)]
    total = [Fraction(0)]
    for tile in masses:
        for p in range(2):
            parity[p].append(parity[p][-1] + tile[p][0])
        total.append(total[-1] + tile[0][1] + tile[1][1])

    score = Fraction(0)
    for left, right in _LOWER_RECTANGLES:
        pair_mass = sum(masses[left][p][0] * masses[right][1 - p][0] for p in range(2))
        best = 0
        for first in range(left):
            left_mass = min(prefix[left] - prefix[first] for prefix in parity)
            for last in range(right + 1, len(masses)):
                right_mass = min(prefix[last + 1] - prefix[right + 1] for prefix in parity)
                total_mass = total[last + 1] - total[first]
                best = max(best, _lower_integral_numerator(left_mass, right_mass, total_mass))
        score += pair_mass * best**2
    return score


def certify_weak_modulation_lower():
    """Return the exact certified lower bound as a Fraction, in nats."""
    # First two positive terms of 2 atanh(1/3) bound log(2) from below.
    assert 2 * (Fraction(1, 3) + Fraction(1, 81)) > Fraction(69, 100)
    # Alternating arctan enclosures in Machin's identity bound pi from above.
    assert (16 * (Fraction(1, 5) - Fraction(1, 3 * 5**3) + Fraction(1, 5 * 5**5))
            - 4 * (Fraction(1, 239) - Fraction(1, 3 * 239**3))) < Fraction(22, 7)
    words = _lower_words()
    assert len(_LOWER_RECTANGLES) == 8
    bin_sum = Fraction(0)
    for index in range(40):
        x_lo, x_hi = Fraction(index, 200), Fraction(index + 1, 200)
        perron = _lower_perron_bounds(x_lo, x_hi)
        bin_sum += min(_lower_word_sum(_lower_parity_bounds(word, x_lo, x_hi, perron))
                       for word in words)
    coefficient = Fraction(69, 100) * Fraction(14, 22)**2
    result = coefficient * bin_sum / (200 * (128 * _LOWER_QUAD_GRID)**2)
    expected = Fraction(
        5755095598047865776634810110658032732621648855273933078231,
        396492800000000000000000000000000000000000000000000000000000000,
    )
    assert result == expected, (result, expected)
    assert result > Fraction("1.45e-5")
    return result


def _lower_main():
    result = certify_weak_modulation_lower()
    print(f"Exact lower certificate (nats): {result}")
    print(f"Certified lower coefficient (nats): {float(result):.16g}")


def certify_weak_modulation_upper():
    scale = 10**16
    subdivisions = 128
    rows = 515

    def ceil_ratio(a, b):
        return (a + b - 1) // b

    def mul_hi(a, b):
        return ceil_ratio(a * b, scale)

    def mul_lo(a, b):
        return a * b // scale

    def div_hi(a, b):
        return ceil_ratio(a * scale, b)

    def sqrt_hi(a):
        return isqrt(scale * a) + 1

    # Enclose the endpoints of both logarithmic grids.
    lower, upper = [scale], [scale]
    for _ in range(2700):
        lower.append(lower[-1] * subdivisions // (subdivisions + 1))
        upper.append(ceil_ratio(upper[-1] * subdivisions, subdivisions + 1))

    total = rectangles = 0
    for i in range(rows):
        z, z_low = upper[i], lower[i + 1]
        w = mul_hi(z, z)
        v = mul_hi(w, w)
        w_low = mul_lo(z_low, z_low)
        v_low = mul_lo(w_low, w_low)
        mu_low = 3 * scale + 4 * v_low
        q_low = v_low * scale // (3 * scale + 6 * v + 4 * mul_hi(v, v))
        assert upper[-1] < q_low

        pivot = 2 * scale + 2 * w if w <= scale // 2 else 6 * scale
        A = div_hi(mul_hi(mul_hi(pivot, scale + v), z), 3 * scale + 3 * v_low)
        p = min(scale, div_hi(mul_hi(mul_hi(v, 3 * scale + 2 * v), scale + v), mu_low))
        s = min(scale, div_hi(mul_hi(mul_hi(v, 2 * v + p), scale + v), mu_low))
        f_low = z_low * scale // (scale + v)
        a = mul_hi(w, z)
        root_p, root_s = sqrt_hi(p), sqrt_hi(s)
        for j, y in enumerate(upper):
            if y < q_low:
                break
            u, u_low = 2 * y, 2 * lower[j + 1]
            X = u * u + a * a
            d = isqrt(X * scale * scale // (X + f_low * f_low)) + 1
            r = ceil_ratio(a * d, u_low)
            cross = scale // 2 if r >= scale else ceil_ratio(r * scale * scale, scale * scale + r * r)
            total += min(scale // 2, mul_hi(A, u) + cross + mul_hi(root_p, d) + root_s)
            rectangles += 1

    z = upper[rows]
    z2 = mul_hi(z, z)
    z3 = mul_hi(z, z2)
    z5 = mul_hi(z2, z3)
    tail = 3 * z + z3 + z5 + 31 * z2
    # Upper bound for log(129/128) from the first three alternating terms.
    area_num = (6 * subdivisions**2 - 3 * subdivisions + 2)**2
    area_den = (6 * subdivisions**3)**2
    enclosure = ceil_ratio(442 * (ceil_ratio(total * area_num, area_den) + tail), 1000)
    assert 1000 * enclosure < 1417 * scale
    print(rectangles, total, tail, enclosure)


if __name__ == "__main__":
    _lower_main()
    certify_weak_modulation_upper()
