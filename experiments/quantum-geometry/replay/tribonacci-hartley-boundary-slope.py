#!/usr/bin/env python3
"""Certify the oscillation and extremal cylinders of a clean half-line profile.

Run from the repository root with
    python3 -B experiments/quantum-geometry/replay/tribonacci-hartley-boundary-slope.py

For W = sigma^infinity(A), sigma(A,B,C) = (AB, AC, A), let w(A,B,C) =
(2,1,0), mu = 2/beta + 1/beta**2 and P(s) = sum_{i<s}(w(W[i])-mu).
The additive normalization used here is

  H(s) = P(s)/2 + sum_{j>=1} (-1)**j c[j] w(W[s+j-1]).

The recurrence below follows by adding the positive integral formulas
c[j] = (8/pi**2) int_0^1 z**(2*j+1) log((1+z)/(1-z))/(1+z*z) dz.
Truncation, rounding and ancestry bounds apply uniformly in s.

Appendix O.2.7.4 derives this one-end profile from the physical open chain
by taking the chain-length limit before the weak-modulation limit.

All reported enclosure endpoints are outward rounded. Decimal multiplication
below is exact integer convolution with a proved carry bound.
"""

from decimal import Decimal, Inexact, localcontext
from fractions import Fraction as F
from math import ceil, floor

M = 2**18
K = 22
J = 100
Q = 10**10
MU_SCALE = 10**65
DIGITS = 16
MIN_FILTER = F(-140266, 100000)
MAX_FILTER = F(146923, 100000)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ceild(n, d):
    return -((-n) // d)


def atan_interval(t, n):
    """Adjacent alternating partial sums enclose arctan(1/t)."""
    value = sum(F((-1)**i, (2*i+1)*t**(2*i+1)) for i in range(n))
    other = value + F((-1)**n, (2*n+1)*t**(2*n+1))
    return min(value, other), max(value, other)


def rounded_kernel():
    a, b = atan_interval(5, 52)
    c, d = atan_interval(239, 18)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    require(4/pi_lo**2 < F(41, 100), "coefficient tail prefactor")
    scale = 10**50
    const_lo = floor(8*scale/pi_hi**2)
    const_hi = ceil(8*scale/pi_lo**2)
    lo = hi = scale//2  # c[0] = 1/2 by clean-energy interchange symmetry
    odd_lo = odd_hi = 0
    signed = []
    for j in range(1, M+1):
        odd_lo += scale//(2*j-1)
        odd_hi += ceild(scale, 2*j-1)
        # c[j] = (8/pi**2) * (1+1/3+...+1/(2j-1))/j - c[j-1].
        lo, hi = (const_lo*odd_lo//(scale*j)-hi,
                  ceild(const_hi*odd_hi, scale*j)-lo)
        quantized = (Q*(lo+hi)+scale)//(2*scale)
        residual = max(abs(quantized*scale-Q*lo), abs(quantized*scale-Q*hi))
        require(10**6*residual <= 500001*scale, "coefficient rounding")
        signed.append(-quantized if j % 2 else quantized)
    return signed, 2*M*F(500001, 10**6*Q)


def centered_weight():
    """Isolate the positive Tribonacci root by integer bisection."""
    scale = 10**80

    def cubic(t):
        return t**3-t*t*scale-t*scale**2-scale**3

    lo, hi = scale, 2*scale
    while hi-lo > 1:
        mid = (lo+hi)//2
        if cubic(mid) < 0:
            lo = mid
        else:
            hi = mid
    mu_lo = F(2*scale, hi)+F(scale**2, hi**2)
    mu_hi = F(2*scale, lo)+F(scale**2, lo**2)
    scaled = round(MU_SCALE*(mu_lo+mu_hi)/2)
    require(scaled-1 < MU_SCALE*mu_lo <= MU_SCALE*mu_hi < scaled+1,
            "rounding of mean weight")
    # d_h=q^h(d0 cos(h theta)+b sin(h theta)). Only contracting roots
    # occur because mu is the Perron letter average.
    q_lo, q_hi = F(737, 1000), F(74, 100)
    require(q_lo**2*F(hi, scale) < 1 < q_hi**2*F(lo, scale), "q bounds")
    cos_abs = (F(hi, scale)-1)/(2*q_lo)
    sin_lo = F(82, 100)
    require(cos_abs**2+sin_lo**2 < 1, "complex-root angle")
    d0, d1 = 2-mu_lo, 3-2*mu_lo
    require(0 < 3-2*mu_hi and 0 < 2-mu_hi, "initial discrepancies")
    b_abs = (d1/q_lo+d0*cos_abs)/sin_lo
    require(d0**2+b_abs**2 < F(11, 10)**2, "discrepancy amplitude")
    return scaled, F(11, 10)*q_hi**J/(2*(1-q_hi))


def substitute(a, b, c):
    return a+b, a+c, a


def coarse_offsets(mean):
    lengths = [(1, 1, 1)]
    weights = [(2, 1, 0)]
    for _ in range(J):
        lengths.append(substitute(*lengths[-1]))
        weights.append(substitute(*weights[-1]))
    # All level-J root types occur in W. At level h+1 each tile starts with
    # A, while B/C children of A/B follow one complete level-h A tile.
    low = high = (0, 0, 0)
    for h in range(J-1, K-1, -1):
        preceding = MU_SCALE*weights[h][0]-mean*lengths[h][0]
        low = min(low), low[0]+preceding, low[1]+preceding
        high = max(high), high[0]+preceding, high[1]+preceding
    return low, high, F(max(lengths[J]), 2*MU_SCALE)


def concatenate(x, y):
    """Length, alternating charge, and min/max of all prefix charges."""
    n, total, lower, upper = x
    m, charge, a, b = y
    if n % 2:
        charge, a, b = -charge, -b, -a
    return n+m, total+charge, min(lower, total+a), max(upper, total+b)


def reflected_tail():
    # A factor of length <= 2**p lies in two neighboring tiles once all tile
    # lengths are >= 2**p. Their prefix spans bound all local signed charges.
    a, b, c = (1, 2, 0, 2), (1, 1, 0, 1), (1, 0, 0, 0)
    bound = F(0)
    prev = 0
    for p in range(64):
        while min(a[0], b[0], c[0]) < 2**p:
            a, b, c = concatenate(a, b), concatenate(a, c), a
        # AB, AC occur in images. A seam has the form AA, BA or CA.
        pairs = ((a, a), (a, b), (a, c), (b, a), (c, a))
        spans = [z[3]-z[2] for x, y in pairs for z in [concatenate(x, y)]]
        current = max(prev, max(spans))
        index = M+1+(2**(p-1) if p else 0)
        # c[l] <= 4 h_l/(pi**2 l); h_l <= 1+log(2l-1)/2.
        # ceil(log2(2*index-1)) is computed exactly.
        bits = (2*index-2).bit_length()
        upper_c = F(41, 100)*(1+F(7, 20)*bits)/index
        bound += (current-prev)*upper_c
        prev = current
    # Abel summation uses sum_p (D_p-D_{p-1}) c[L_p].
    # At p=64+r take D_p <= 156(p+2)^2. Indeed the alternating charges
    # of sigma^(4j)(A,B,C) are (2,2-(-1)^j,2-(2j+2)(-1)^j).
    # Each prefix therefore costs <= 2+13*j*j+39*j. An interval of
    # length <=2^p fits in two tiles at j=floor(log_7(2^p))+1.
    # Four prefix bounds give <=156(p+2)^2. Now L_p >= 2^(p-1),
    # p+2 <= 66(r+1), 1+0.35(p+2) <=25(r+1), and sum (r+1)^3/2^r=52.
    return bound+F(41*156*66**2*25*52, 100*2**63)


def convolution_digits(window, packed_kernel):
    # The decimal product has at most the following many digits. Any
    # inexact arithmetic raises. Each base-10^DIGITS digit has no carry.
    slots = tuple(str(i).zfill(DIGITS) for i in range(3))
    with localcontext() as ctx:
        ctx.prec = DIGITS*(len(window)+M)+1
        ctx.Emin, ctx.Emax = -999999999, 999999999
        ctx.traps[Inexact] = True
        packed_word = Decimal(''.join(slots[i] for i in window))
        product = packed_word*packed_kernel
        return format(product, 'f').zfill(DIGITS*(len(window)+M-1))


def common_prefix(prefix, candidate):
    if prefix is None:
        return candidate
    for i, (a, b) in enumerate(zip(prefix, candidate)):
        if a != b:
            return prefix[:i]
    return prefix[:len(candidate)]


def certify():
    signed, kernel_rounding = rounded_kernel()
    mean, ancestry_tail = centered_weight()
    low, high, mean_rounding = coarse_offsets(mean)
    local_tail = reflected_tail()
    error = local_tail + kernel_rounding + ancestry_tail + mean_rounding

    tiles = (bytes([2]), bytes([1]), bytes([0]))  # A, B, C
    for _ in range(K-1):
        tiles = substitute(*tiles)
    shared = tiles[0][:M-1]
    require(len(shared) == M-1, "common prefix of every level-K tile")
    tiles = substitute(*tiles)

    coefficients = [Q+x for x in signed[::-1]]
    require(min(coefficients) >= 0 and 2*M*max(coefficients) < 10**DIGITS,
            "convolution coefficient carries")
    packed = Decimal(''.join(str(x).zfill(DIGITS) for x in coefficients))
    unit = 2*MU_SCALE*Q
    lower_integer = upper_integer = None
    min_count = max_count = 0
    min_prefix = max_prefix = None
    for x, tile in enumerate(tiles):
        # W uses zero-based half-open bond indices. The next tile has prefix
        # shared regardless of its type. Each offset here is a legal start.
        window = tile+shared
        digits = convolution_digits(window, packed)
        weight_sum = sum(window[:M])
        prefix_sum = 0
        for i, weight in enumerate(tile):
            start = DIGITS*(i+M-1)
            signed_sum = int(digits[start:start+DIGITS])-Q*weight_sum
            local = (MU_SCALE*prefix_sum-i*mean)*Q+2*MU_SCALE*signed_sum
            lower = local+low[x]*Q
            upper = local+high[x]*Q
            if lower_integer is None or lower < lower_integer:
                lower_integer = lower
            if upper_integer is None or upper > upper_integer:
                upper_integer = upper
            if lower*MIN_FILTER.denominator <= MIN_FILTER.numerator*unit:
                min_count += 1
                length = 2048 if min_prefix is None else len(min_prefix)
                min_prefix = common_prefix(min_prefix, window[i:i+length])
            if upper*MAX_FILTER.denominator >= MAX_FILTER.numerator*unit:
                max_count += 1
                length = 2048 if max_prefix is None else len(max_prefix)
                max_prefix = common_prefix(max_prefix, window[i:i+length])
            prefix_sum += weight
            if i+M < len(window):
                weight_sum += window[i+M]-weight

    lower, upper = F(lower_integer, unit), F(upper_integer, unit)
    require(lower+2*error <= MIN_FILTER and upper-2*error >= MAX_FILTER,
            "cylinder filter must retain each extremizer")
    reference = tiles[0][180719:182767]  # level-K A is a prefix of W.
    require(min_prefix == reference, "minimizing prefix")
    require(max_prefix is not None, "maximizing prefix")
    max_word = ''.join('CBA'[i] for i in max_prefix)
    gap = upper-lower
    lo = floor(10000*(gap-2*error))
    hi = ceil(10000*(gap+2*error))

    # Formatting of the finite scores is informational; every comparison above
    # and the printed outward diameter enclosure use exact rational arithmetic.
    print(f"M={M}  tile level={K}  ancestry level={J}")
    print(f"truncated minimum {float(lower):.12f}  maximum {float(upper):.12f}")
    print(f"Abel tail <= {ceil(local_tail*10**12)}/10^12")
    print(f"total error per endpoint <= {ceil(error*10**12)}/10^12")
    print(f"clean diameter in [{lo}/10000, {hi}/10000]")
    print(f"minimum: {min_count} tile offsets; prefix W[180719:182767] ({len(reference)} bonds)")
    print(f"maximum: {max_count} tile offsets; prefix {max_word} ({len(max_word)} bonds)")


if __name__ == "__main__":
    certify()
