"""Certify every inconclusive depth of an eventually periodic ordered address.

Run this file with Python 3 to replay the uniform two-frame-period example.
exceptional_depths(prefix, period) accepts base-64 digits in reading order.
"""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

reader = run_path(str(Path(__file__).with_name("robin-lcm-endpoint-reader.py")))
endpoint_index = reader["endpoint_index"]
log_interval = reader["log_interval"]


def digit_value(digits):
    value = 0
    for digit in digits:
        if type(digit) is not int or not 0 <= digit < 64:
            raise ValueError("Expected an integer digit from 0 through 63")
        value = 64 * value + digit
    return value


def periodic_limit(prefix, period):
    """Return u = 1 + 0.prefix(period) in base 64, including u = 2."""
    if not period:
        raise ValueError("Expected a nonempty period")
    period_denominator = 64**len(period) - 1
    tail = Fraction(digit_value(period), period_denominator)
    return 1 + (digit_value(prefix) + tail) / 64**len(prefix)


def separation(u):
    """Lower-bound the distance from log_64(u) to alpha*64**j modulo one."""
    if u == 1:
        # alpha = 128/63 and 64**j is always 1 modulo 63.
        return Fraction(2, 63)
    denominator = (Fraction(128, 63) / u).denominator
    if u == 2:
        # alpha = 64/63 and log_64(2) = 1/6.
        return Fraction(19, 126)

    precision = max(20, denominator.bit_length())
    while True:
        log_u_low, log_u_high = log_interval(u.numerator, u.denominator, precision)
        log_two_low, log_two_high = log_interval(2, 1, precision)
        low = denominator * log_u_low / (6 * log_two_high)
        high = denominator * log_u_high / (6 * log_two_low)
        floor = low.__floor__()
        distance = min(low - floor, floor + 1 - high)
        # The center lies strictly between two integers for every rational 1<u<2.
        if distance > high - low:
            return distance / denominator
        precision *= 2


def exceptional_depths(prefix, period):
    """List positive depths where the finite-address reader returns None."""
    gap = separation(periodic_limit(prefix, period))
    address = 1
    exceptions = []
    depth = 1
    while depth < 2 or 100_000 * depth**3 * gap.denominator >= 8**depth * gap.numerator:
        offset = depth - 1 - len(prefix)
        digit = prefix[depth - 1] if offset < 0 else period[offset % len(period)]
        address = 64 * address + digit
        if endpoint_index(address, depth) is None:
            exceptions.append(depth)
        depth += 1
    # The error bound 100000*t**3/8**t decreases for all t >= 2.
    return exceptions


def main():
    # All 64**2 ordered cycles. The full stream includes the initial two digits.
    period_denominator = 64**2 - 1
    min_gap = min(separation(1 + Fraction(v, period_denominator))
                  for v in range(period_denominator + 1))
    assert min_gap > Fraction(1, 11_000_000)
    assert Fraction(100_000 * 18**3, 8**18) < min_gap

    # The lower and upper guards of the finite-address reader are increasing
    # in the address. In these bands its two extremes already agree.
    for depth in range(6, 18):
        start = 64**depth
        assert endpoint_index(start, depth) == endpoint_index(2 * start - 1, depth) == 1
    outcomes = Counter(tuple(exceptional_depths([], divmod(word, 64))) for word in range(4096))
    assert outcomes == {(1, 2, 3, 4, 5): 2312, (1, 2, 3, 4): 1784}
    print("2312 cycles abstain at depths 1 to 5, and 1784 abstain at depths 1 to 4.")
    print("All 4096 two-digit cycles are decided from depth 6. The zero cycle needs depth 6.")
    print("The single digit [31] with tail [63] gives the same rational limit")
    print("as [32] with tail [0]. Each expansion is replayed using its own digits:")
    for prefix, period in [([31], [63]), ([32], [0])]:
        print(prefix, period, periodic_limit(prefix, period), exceptional_depths(prefix, period))


if __name__ == "__main__":
    main()
