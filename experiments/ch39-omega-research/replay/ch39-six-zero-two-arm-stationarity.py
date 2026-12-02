#!/usr/bin/env python3
"""Certify two phase-distance minima for each winding sign at six zeta zeros."""

from itertools import product

from flint import acb, arb, ctx


LIMIT = 2**53
SCALE_BITS = 160
SCALE = 2**SCALE_BITS
THRESHOLD_BITS = 65
MINIMUM_BITS = 80
# Ordinal, nearest lift, exact height endpoints, dyadic denominator exponent.
# The first four brackets are from 6ac4813ce, the last two from 32a07d22.
WITNESSES = (
    (11261467729, 32672857, (64865539072772435363584, 64865539072772435524394), 44),
    (17407131733, 49436372, (98146204954838003659757, 98146204954838003820567), 44),
    (8533062591, 25101755, (49834603375751943190948, 49834603375751943595951), 44),
    (9246927185, 27092488, (53786812672752152966864, 53786812672752153371867), 44),
    (2852211511, 8877903, ("1001884150.15625", "1001884150.1875"), 0),
    (1665780304, 5336817, ("602267490.9375", "602267490.953125"), 0),
)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def hardy_sign(height, log_pi):
    theta = acb(arb(1)/4, height/2).lgamma().imag - height*log_pi/2
    hardy = (acb(0, theta).exp()*acb(arb(1)/2, height).zeta()).real
    require(hardy > 0 or hardy < 0, f"undecided Hardy Z at {height}")
    return 1 if hardy > 0 else -1


def isolate(ordinal, endpoints, bits, log_pi):
    left, right = (arb(value)/2**bits for value in endpoints)
    require(left.is_exact() and right.is_exact() and left < right, "exact height bracket")
    counts = left.zeta_nzeros(), right.zeta_nzeros()
    require(all(count.is_exact() for count in counts) and counts == (ordinal-1, ordinal),
            f"full-strip counts for ordinal {ordinal}")
    signs = hardy_sign(left, log_pi), hardy_sign(right, log_pi)
    require(signs[0] == -signs[1], f"strict opposite Hardy signs for ordinal {ordinal}")
    while right-left >= arb(2)**-171:
        midpoint = (left+right)/2
        require(midpoint.is_exact(), "exact dyadic midpoint")
        if hardy_sign(midpoint, log_pi) == signs[0]:
            left = midpoint
        else:
            right = midpoint
    print(f"{ordinal}: counts=({ordinal-1},{ordinal}), Hardy signs={signs}", flush=True)
    return left.union(right)


def integer(value):
    result = value.unique_fmpz()
    require(result is not None, f"unique integer required for {value}")
    return int(result)


def outward(value):
    scaled = SCALE*value
    return integer(scaled.lower().floor()), integer(scaled.upper().ceil())


def floor_sum(n, modulus, slope, offset):
    """Sum floor((slope*i + offset)/modulus) for 0 <= i < n."""
    total = 0
    while True:
        slope_quotient, slope = divmod(slope, modulus)
        offset_quotient, offset = divmod(offset, modulus)
        total += slope_quotient*n*(n-1)//2 + offset_quotient*n
        next_n, next_offset = divmod(slope*n + offset, modulus)
        if not next_n:
            return total
        n, modulus, slope, offset = next_n, slope, modulus, next_offset


def band_count(n, modulus, slopes, offsets, width):
    """Count integer pairs (j,m) in the closed band for 1 <= j <= n."""
    lo, hi = slopes
    low_offset, high_offset = offsets
    return (n + floor_sum(n, modulus, hi, hi + high_offset + width)
            + floor_sum(n, modulus, -lo, -lo - low_offset + width))


def exercise_integer_count():
    samples = 0
    for modulus, n, lo, hi, low_offset, high_offset, width in product(
            (1, 3, 7), range(9), range(-4, 5), range(-4, 5),
            (-8, -3, 0, 3, 8), (-8, -3, 0, 3, 8), (0, 1, 3)):
        if lo > hi or low_offset > high_offset:
            continue
        # Enumerate actual integer pairs with a deliberately oversized fixed m range.
        # Here both scaled endpoints have absolute value <= 43 and modulus >= 1.
        count = sum(
            lo*j + low_offset - width <= modulus*m <= hi*j + high_offset + width
            for j in range(1, n+1)
            for m in range(-43, 44)
        )
        require(band_count(n, modulus, (lo, hi), (low_offset, high_offset), width) == count,
                f"brute-force mismatch: {(modulus, n, lo, hi, low_offset, high_offset, width)}")
        samples += 1
    print(f"closed-band brute-force checks={samples}", flush=True)


def minimum_certificate(slopes, offsets):
    def count(last, width):
        return band_count(last, SCALE, slopes, offsets, width)

    threshold_count = count(LIMIT, 2**(SCALE_BITS-THRESHOLD_BITS))
    unit = 2**(SCALE_BITS-MINIMUM_BITS)
    low, high = -1, 2**(MINIMUM_BITS-1)
    require(count(LIMIT, high*unit) >= 1, "every real has an integer within one half")
    while high-low > 1:
        middle = (low+high)//2
        if count(LIMIT, middle*unit):
            high = middle
        else:
            low = middle
    require(low >= 0 and count(LIMIT, low*unit) == 0, "strict minimum lower bound")
    require(count(LIMIT, high*unit) == 1, "unique candidate in the first occupied window")
    before, after = 0, LIMIT
    while after-before > 1:
        middle = (before+after)//2
        if count(middle, high*unit):
            after = middle
        else:
            before = middle
    # Check that the same integer lies near the entire outward interval at the witness.
    lower = slopes[0]*after + offsets[0]
    upper = slopes[1]*after + offsets[1]
    nearest = (upper+high*unit)//SCALE
    upper_distance = max(abs(lower-nearest*SCALE), abs(upper-nearest*SCALE))
    require(upper_distance < high*unit, "strict minimum upper bound")
    return threshold_count, low, high, after, nearest


def main():
    exercise_integer_count()
    ctx.prec, ctx.threads = 256, 1
    pi = arb.pi()
    log_pi = pi.log()
    period = 2*pi
    theta724, theta804 = ((1-arb(s)/1734).acos() for s in (724, 804))
    difference = (theta804-theta724)/period
    prime_clock = arb(2).log()/period
    print(f"p=2, N={LIMIT}, endpoints / 2^{SCALE_BITS}, minima / 2^{MINIMUM_BITS}", flush=True)
    for ordinal, lift, endpoints, bits in WITNESSES:
        height = isolate(ordinal, endpoints, bits, log_pi)
        d = lift-difference*height
        require(abs(d) < arb(1)/2, f"nearest Wilson lift at ordinal {ordinal}")
        raw_r = height*prime_clock
        r = raw_r-integer(raw_r.floor())
        require(0 < r < 1, f"prime phase lift at ordinal {ordinal}")
        d_lo, d_hi = outward(d)
        r_lo, r_hi = outward(r)
        twice_r_minus_half = 2*r_lo-SCALE//2, 2*r_hi-SCALE//2
        print(f"  d=[{d_lo},{d_hi}] r=[{r_lo},{r_hi}]", flush=True)
        for sign, slopes in ((1, (d_lo, d_hi)), (-1, (-d_hi, -d_lo))):
            for mode, offsets in (("A", (0, 0)), ("B", twice_r_minus_half)):
                count, low, high, j, nearest = minimum_certificate(slopes, offsets)
                print(f"  {ordinal} {sign:+d} {mode} {count} ({low},{high}) {sign*j} {nearest}",
                      flush=True)
                require(count == 0,
                        f"candidate in 2^-{THRESHOLD_BITS} window at {ordinal}, {sign:+d}, {mode}")


if __name__ == "__main__":
    main()
