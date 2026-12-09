from fractions import Fraction
from math import isqrt


BETA_SQUARED = Fraction(32, 3)
BETA_LOW = Fraction(3265986, 10**6)
BETA_HIGH = Fraction(3265987, 10**6)


def nearest_odd(blocks):
    lower_integer = isqrt(32 * blocks**2 // 3)
    return 2 * (lower_integer // 2) + 1


def check_threshold():
    assert BETA_LOW**2 < BETA_SQUARED < BETA_HIGH**2
    distances = []
    for blocks in range(1, 94):
        odd = nearest_odd(blocks)
        low, high = blocks * BETA_LOW, blocks * BETA_HIGH
        assert odd - 1 < low <= high < odd + 1
        distance_lower = max(low - odd, odd - high)
        assert distance_lower > Fraction(1, 100)
        distances.append((distance_lower, blocks))
    assert min(distances) == (Fraction(2039, 200000), 15)
    blocks = 94
    odd = nearest_odd(blocks)
    assert odd == 307 and 3 * odd**2 - 32 * blocks**2 == -5
    distance_upper = Fraction(5, 6 * odd)
    assert (Fraction(22, 14) * distance_upper)**4 < Fraction(4, 10**10)
    print('PASS: the fixed probe first falls below 10^-8 at 94 blocks, or 564 pulses per arm.')


def check_pell_sequence():
    odd, blocks = 1, 0
    counts = [blocks]
    for _ in range(12):
        odd, blocks = 49*odd + 160*blocks, 15*odd + 49*blocks
        assert odd % 2 == 1 and 3 * odd**2 - 32 * blocks**2 == 3
        assert odd == nearest_odd(blocks)
        counts.append(blocks)
    assert counts[:3] == [0, 15, 1470]
    assert all(c == 98*b-a for a, b, c in zip(counts, counts[1:], counts[2:]))
    # Every odd residue has square one modulo eight.
    assert {3 * odd**2 % 8 for odd in range(1, 8, 2)} == {3}
    print('PASS: Pell invariant, nearest-odd property, and block growth recurrence.')


def check_base_records():
    low_best = high_best = Fraction(1)
    records = []
    for blocks in range(1, 16):
        odd = nearest_odd(blocks)
        low, high = blocks * BETA_LOW - odd, blocks * BETA_HIGH - odd
        assert low * high > 0
        distance_low, distance_high = sorted((abs(low), abs(high)))
        if distance_high < low_best:
            low_best, high_best = distance_low, distance_high
            records.append((odd, blocks))
        else:
            assert distance_low > high_best
    assert records == [(3, 1), (13, 4), (49, 15)]
    beta = BETA_LOW
    assert 50 < 17 * beta  # (Lambda + 1)/(2 beta) < 16.
    print('PASS: the three record families have exact base records and order bounds.')


if __name__ == '__main__':
    check_pell_sequence()
    check_threshold()
    check_base_records()
