"""Certify the fixed shortest 63-frame calibration trace for a permuted 64-gate table.

Only the actual name at each frame is observed. Its Robin margin is read
from depth 3 onward with absolute error at most 1/1024. The calculations for
alternative digits below are predictions from the known prefix.
"""

from math import isqrt

from flint import arb, ctx


TRACE = (
    17, 13, 32, 0, 60, 48, 18, 36, 6, 30, 28, 8, 24, 12, 40, 44,
    42, 10, 26, 16, 35, 56, 46, 20, 34, 54, 45, 4, 14, 50, 52, 62,
    55, 22, 2, 63, 38, 25, 27, 57, 15, 39, 9, 51, 21, 3, 58, 5,
    33, 23, 1, 31, 59, 19, 43, 29, 11, 7, 47, 37, 41, 49, 53,
)
LIMIT = 2**13


def initial_margin(parent, euler_factor):
    """Compare the first scalar supplied by the protocol with every depth-3 address."""
    low = 64**3
    high = 2 * low
    assert 64**2 <= 5040 < low and low <= parent < high
    sigma = [0] * (high - low)
    for divisor in range(1, high):
        first = ((low + divisor - 1) // divisor) * divisor
        for n in range(first, high, divisor):
            sigma[n - low] += divisor

    # This layer-wide lower bound lets an exact ratio exclude most addresses.
    assert euler_factor * arb(low).log().log() > arb(4495175) / 1000000
    finalists = 0
    for n, numerator in enumerate(sigma, low):
        if n * (4495175 - 176390) > 1000000 * numerator:
            assert n != parent
            continue
        finalists += 1
        margin = euler_factor * arb(n).log().log() - arb(numerator) / n
        if n == parent:
            assert margin < arb(165218) / 1000000
        else:
            assert margin > arb(176390) / 1000000
    assert finalists == 4
    return arb(176390 - 165218) / 1000000


def margin_bounds(n, primes, euler_factor):
    """Bound sigma(n)/n even when n has a large unfactored cofactor."""
    remainder = n
    known_sigma = 1
    for p in primes:
        local_sigma = 1
        while remainder % p == 0:
            remainder //= p
            local_sigma = p * local_sigma + 1
        known_sigma *= local_sigma
        if remainder < p * p:
            if remainder > 1:  # No prime up to p divides the remaining factor.
                known_sigma *= remainder + 1
            remainder = 1
            break
    lower_ratio = arb(known_sigma) / (n // remainder)
    # Every remaining prime exceeds 2**13. Counting with multiplicity,
    # there are at most floor(log2(remainder)/13) such factors.
    max_factors = (remainder.bit_length() - 1) // 13
    upper_ratio = lower_ratio * (arb(LIMIT) / (LIMIT - 1))**max_factors
    reference = euler_factor * arb(n).log().log()
    return reference - upper_ratio, reference - lower_ratio


def main():
    ctx.prec = 128
    error = arb(1) / 1024
    all_names = set(range(64))
    assert len(TRACE) == len(set(TRACE)) == 63
    assert all_names.difference(TRACE) == {61}
    q = 1
    for digit in TRACE[:3]:
        q = 64 * q + digit
    assert q == 332640
    euler_factor = arb.const_euler().exp()
    initial_gap = initial_margin(q, euler_factor)
    assert initial_gap > arb(1117) / 100000 > 2 * error

    primes = [p for p in range(2, LIMIT + 1)
              if all(p % divisor for divisor in range(2, isqrt(p) + 1))]
    known = set(TRACE[:3])
    frame_gaps = {}
    for depth, digit in enumerate(TRACE[3:], 4):
        least_gap = None
        # The name is new, so bijectivity excludes every already assigned digit.
        low, high = margin_bounds(64 * q + digit, primes, euler_factor)
        for alternative in all_names - known - {digit}:
            other_low, other_high = margin_bounds(64 * q + alternative, primes, euler_factor)
            gap = (low - other_high).max(other_low - high)
            assert gap > arb(153136) / 10000000 > 2 * error
            least_gap = gap if least_gap is None else least_gap.min(gap)
        frame_gaps[depth] = least_gap
        q = 64 * q + digit
        known.add(digit)
    assert all_names - known == {61}
    assert all(frame_gaps[42] < gap for depth, gap in frame_gaps.items() if depth != 42)
    # With fewer than 63 distinct observed names, swapping two unseen images
    # preserves every earlier integer and scalar report.
    print("First usable depth 3, address 332640, gap above", initial_gap)
    print("Minimum certified interval separation, at frame 42:", frame_gaps[42])
    print("Observed 63 distinct names. The remaining name has digit 61.")


if __name__ == "__main__":
    main()
