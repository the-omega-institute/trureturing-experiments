"""Certify the first crossing-time difference after one complementary-slot flip.

Run with Python 3. A window [start, stop) contains start through stop - 1.
The crossing-time error estimate comes from the clock proof in Chapter 30.
"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

log_interval = run_path(str(Path(__file__).with_name("robin-lcm-endpoint-reader.py")))["log_interval"]
endpoint_bounds = run_path(str(Path(__file__).with_name("robin-endpoint-moments.py")))["endpoint_bounds"]
LOG_TWO = log_interval(2, 1, 24)
MARGIN = Fraction(1, 500)
EXPECTED = (
    ((-1, 2), (-2, 1)),
    ((0, 47), (-1, 1), (-1, 1), (0, 47), (0, 47)),
    ((0, 24),),
    ((0, 7), (0, 6)),
)


def log64(value):
    lo, hi = log_interval(value.numerator, value.denominator, 24)
    return lo / (6 * LOG_TWO[1]), hi / (6 * LOG_TWO[0])


def crossing(linear, log_bounds, radius):
    """Enclose the center and certify its distance from both adjacent integers."""
    lo, hi = linear - log_bounds[1], linear - log_bounds[0]
    whole = lo // 1
    assert whole + radius < lo <= hi < whole + 1 - radius
    return whole + 1


def clocks(row, n, j):
    u = Fraction(10 + row, 9)
    v = u + Fraction(7 * (7 - 2 * row), 64**n)
    scaled = Fraction(128 * 64**j, 63)
    return tuple(crossing(scaled / w, log64(w), Fraction(1, 1000)) for w in (v, u))


def verify_row(row, expected):
    u = Fraction(10 + row, 9)
    coefficient = Fraction(128, 63) / u
    relative = 7 * (7 - 2 * row) / u
    shift = coefficient * relative
    logarithm = log64(u)
    period = len(expected)
    assert (64 * coefficient * (64**period - 1)).denominator == 1

    # For h = j-n <= 0 the exact center shift differs from shift*64**h
    # by at most (shift+1)*relative/64**n, since log(1+x)/log(64) <= x.
    assert (shift + 1) * relative / 64**11 < MARGIN / 2
    for residue, entry in enumerate(expected):
        n = 11 + (residue - 11) % period
        windows = []
        for h in range(-3, 1):
            phase = (coefficient * 64**(n+h)) % 1
            later = crossing(phase, logarithm, MARGIN)
            earlier = crossing(phase - shift * Fraction(64)**h, logarithm, MARGIN)
            if h == -3:
                # At smaller h the shift is smaller; every j phase occurs in this loop.
                assert earlier == later
            if earlier < later:
                windows.append((h, later - earlier))
        assert windows[0] == entry

    def small_index(q):
        _, base, lo, hi = endpoint_bounds(q)
        assert lo > 0 or hi < 0
        return base + (lo > 0)

    first = 7 * (row + 1)
    flipped = 7 * (8 - row)
    first_indices = tuple(small_index(64 + digit) for digit in (first, flipped))
    second_indices = tuple(small_index(64 * (64 + digit) + first) for digit in (first, flipped))
    assert second_indices == (1, 1)
    assert first_indices == ((0, 1) if row < 2 else (0, 0))
    for n in range(1, 11):
        for j in range(1, n + 1):
            start, stop = clocks(row, n, j)
            if start < stop:
                break
        assert start < stop
        if n == 1:
            if first_indices[0] != first_indices[1]:
                start, stop = 1, 2
            print(f"row {row}, flip 1: [{start}, {stop})")
        else:
            assert (j - n, stop - start) == expected[n % period]
        if row == 2 and n == 2:
            assert (start, stop) == (6218, 6242)
            print(f"row 2, flip 2: [{start}, {stop})")
    print(f"row {row} by flip position modulo {period}: {expected}")


if __name__ == "__main__":
    # Every positive-level center exceeds 64. The clock proof bounds the
    # sign error at the adjacent integer depths by the decreasing expression below.
    t = 63
    assert Fraction(756 * t * (6*t+1)**2, 8**t) + Fraction(t+1, 64**t) < MARGIN / 2
    for row, expected in enumerate(EXPECTED):
        verify_row(row, expected)
