"""Compare two deterministic frames on a zero-gate ray using rational bounds.

Run "python3 robin-two-frame-test.py 5042". A positive lower bound on the
reported gain certifies negative Robin margins at both displayed frames.
With --endpoint-frame K, enclose R(64**K * n) directly from n and K.
"""

import argparse
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path


reader = run_path(str(Path(__file__).with_name("robin-three-frame-certificate.py")))
log_bounds = reader["log_bounds"]
robin_constant = reader["robin_constant"]
dyadic_enclosure = reader["dyadic_enclosure"]


def choose_frame(n, bits):
    """Return k in [x+1,x+3] and bounds on log(1 + k*log(64)/log(n)).

    Here x is the exact real solution of log(1 + x*log(64)/log(n))
    = log(log(n))/(2**(v2(n)+1) - 1).
    """
    length = n.bit_length()
    denominator = 2 * (n & -n) - 1
    tolerance = Fraction(1, 16 * length**2)
    precision = bits
    while True:
        y_lo, y_hi = log_bounds(Fraction(n), precision)
        h_lo, h_hi = log_bounds(Fraction(64), precision)
        target_lo = log_bounds(y_lo, precision)[0] / denominator
        target_hi = log_bounds(y_hi, precision)[1] / denominator

        def ruler_step(k):
            low = log_bounds(1 + k * h_lo / y_hi, precision)[0]
            high = log_bounds(1 + k * h_hi / y_lo, precision)[1]
            return low, high

        # 0 < x < length**2. On this interval the derivative exceeds
        # 1/(2*length**2), even when the comparison straddles equality.
        left, right = 0, length**2
        while right - left > 1:
            mid = (left + right) // 2
            low, high = ruler_step(mid)
            if high <= target_lo:
                left = mid
            elif low >= target_hi:
                right = mid
            elif high - low + target_hi - target_lo <= tolerance:
                k = mid + 2
                return k, ruler_step(k)
            else:
                break
        else:
            k = right + 1
            return k, ruler_step(k)
        precision *= 2


def odd_ratio_lower_bound(n, blocks):
    """Enclose the odd divisor ratio from below using coprime divisor powers."""
    remaining = n // (n & -n)
    product = 1
    ratio = Fraction(1)
    for base, exponent in blocks:
        if type(base) is not int or base < 3 or base % 2 == 0:
            raise ValueError("a divisor block needs an odd base >= 3")
        if type(exponent) is not int or exponent < 1:
            raise ValueError("a divisor block needs a positive exponent")
        if gcd(product, base) != 1:
            raise ValueError("divisor block bases must be pairwise coprime")
        if exponent * (base.bit_length() - 1) >= remaining.bit_length():
            raise ValueError("the divisor power does not divide the odd part")
        power = base**exponent
        remaining, remainder = divmod(remaining, power)
        if remainder:
            raise ValueError("the divisor power does not divide the odd part")
        product *= base
        ratio *= Fraction(base*power - 1, (base - 1)*power)
    return ratio


def odd_ratio_bounds(n, cutoff=None):
    """Bound D(odd(n)) by trial division, retaining a bound for the cofactor."""
    if cutoff is None:
        length = n.bit_length()
        cutoff = length * (1 + isqrt(length - 1))
    remaining = n // (n & -n)
    ratio = Fraction(1)
    base = 3
    while base <= cutoff and base*base <= remaining:
        power = 1
        while remaining % base == 0:
            remaining //= base
            power *= base
        if power > 1:
            ratio *= Fraction(base*power - 1, (base - 1)*power)
        base += 2
    if remaining == 1:
        return ratio, ratio
    low = ratio * Fraction(remaining + 1, remaining)
    if base*base > remaining:
        return low, low
    # All remaining primes exceed cutoff. Each contributes at most 1+1/cutoff.
    count = (remaining.bit_length() - 1) // (cutoff.bit_length() - 1)
    high = ratio * Fraction(cutoff + 1, cutoff)**count
    return low, high


def endpoint_margin(n, k, bits):
    """Enclose R(64**k * n) within 2**(-bits) using only the input bit lengths and 2**bits."""
    if type(n) is not int or n < 1 or type(k) is not int or k < 0:
        raise ValueError("expected a positive parent and a nonnegative frame")
    if type(bits) is not int or bits < 0:
        raise ValueError("expected nonnegative accuracy bits")
    if k < 3 and (n << (6 * k)) <= 5040:
        raise ValueError("the endpoint must exceed 5040")

    length = n.bit_length()
    odd_lo, odd_hi = odd_ratio_bounds(n, (length + 2)**2 << (bits + 5))
    exponent = (n & -n).bit_length() - 1 + 6*k
    if exponent >= bits + length.bit_length() + 4:
        # D(odd(n)) < length + 1, so the entire dyadic correction is tiny.
        ratio_lo = 2 * odd_lo - Fraction(1, 1 << (bits + 4))
        ratio_hi = 2 * odd_hi
    else:
        factor = 2 - Fraction(1, 1 << exponent)
        ratio_lo, ratio_hi = factor * odd_lo, factor * odd_hi

    tolerance = Fraction(1, 1 << bits)
    precision = bits + (length + (k + 1).bit_length()).bit_length() + 8
    while True:
        c_lo, c_hi = robin_constant(precision)
        n_lo, n_hi = log_bounds(Fraction(n), precision)
        h_lo, h_hi = log_bounds(Fraction(64), precision)
        # Only the logarithm of the represented integer is ever formed.
        ruler_lo = c_lo * log_bounds(n_lo + k*h_lo, precision)[0]
        ruler_hi = c_hi * log_bounds(n_hi + k*h_hi, precision)[1]
        low, high = dyadic_enclosure(ruler_lo - ratio_hi, ruler_hi - ratio_lo, bits + 4)
        if high - low <= tolerance:
            return low, high
        precision *= 2


def compare(n, blocks=None):
    """At one selected later frame certify a gain or report its enclosure."""
    if type(n) is not int or n <= 5040:
        raise ValueError("the starting integer must exceed 5040")
    bits = 2 * n.bit_length().bit_length() + 64
    k, (step_lo, step_hi) = choose_frame(n, bits)
    c_lo, c_hi = robin_constant(bits + 8)
    if blocks is None:
        odd_lo, odd_hi = odd_ratio_bounds(n)
    else:
        odd_lo = odd_hi = odd_ratio_lower_bound(n, blocks)
    factor = (1 - Fraction(1, 1 << (6*k))) / (n & -n)
    low, high = dyadic_enclosure(
        factor * odd_lo - c_hi * step_hi, factor * odd_hi - c_lo * step_lo, bits
    )
    if low > 0:
        status = "certified"
    elif blocks is not None:
        status = "lower bound insufficient"
    elif high <= 0:
        status = "no margin decrease"
    else:
        status = "inconclusive"
    return k, status, (low, high)


def decimal_or_binary(word):
    base = 2 if word.lstrip("+-").lower().startswith("0b") else 10
    return int(word, base)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=decimal_or_binary)
    parser.add_argument(
        "--odd-block", nargs=2, type=int, action="append", metavar=("BASE", "EXP"),
        help="use powers dividing the odd part to certify a lower bound without factoring",
    )
    parser.add_argument("--endpoint-frame", type=decimal_or_binary, metavar="K",
                        help="enclose the absolute margin at frame K (decimal or 0b binary)")
    parser.add_argument("--precision-bits", type=int, metavar="P",
                        help="absolute endpoint interval width at most 2**(-P), default 32")
    args = parser.parse_args()
    if args.endpoint_frame is not None:
        if args.odd_block is not None:
            parser.error("--odd-block supplies a one-sided bound for the two-frame comparison")
        bits = 32 if args.precision_bits is None else args.precision_bits
        try:
            low, high = endpoint_margin(args.n, args.endpoint_frame, bits)
        except ValueError as exc:
            parser.error(str(exc))
        print(f"R(64**K * n) in [{low}, {high}]")
        if high < 0:
            print("strictly negative endpoint")
        elif low > 0:
            print("strictly positive endpoint")
        else:
            print("interval contains zero")
        parser.exit()
    if args.precision_bits is not None:
        parser.error("--precision-bits requires --endpoint-frame")
    try:
        k, status, (low, high) = compare(args.n, args.odd_block)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"later frame: {k}")
    if args.odd_block is None:
        print(f"R(n) - R(64**{k}*n) in [{low}, {high}]")
    else:
        print(f"R(n) - R(64**{k}*n) >= {low}")

    print(status)
