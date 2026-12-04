"""Enclose the LCM-endpoint Robin step using exact prime power sums.

For an integer cutoff z >= 64, return bounds on log Q at the smaller
of the two candidate indices. Positive log Q certifies a descending
step. The program uses only the standard library and the neighboring
endpoint reader's directed logarithm. absolute_score_bounds separately
checks the absolute Robin inequality at a specified legal integer.
Run with "prime-frame P" to certify a score change when P enters the LCM.
"""

import argparse
from fractions import Fraction
from math import comb, isqrt, lcm
from pathlib import Path
from runpy import run_path

log_interval = run_path(str(Path(__file__).with_name("robin-lcm-endpoint-reader.py")))["log_interval"]


def prime_moments(z, degree):
    """Return sums of p**k for p <= v on the distinct quotient grid."""
    root = isqrt(z)
    nodes = sorted(set(range(root + 1)) | {z // i for i in range(1, root + 1)}, reverse=True)
    coefficients = [[comb(k + 1, i) for i in range(k)] for k in range(degree + 1)]
    table = {}
    for v in nodes:
        # Telescoping (n+1)**(k+1) - n**(k+1) gives sums over 1..v.
        sums = []
        for k, row in enumerate(coefficients):
            remainder = (v + 1)**(k + 1) - 1 - sum(c * a for c, a in zip(row, sums))
            sums.append(remainder // (k + 1))
        table[v] = [a - 1 for a in sums] if v else sums

    small_primes = []
    for p in range(2, root + 1):
        prior = table[p - 1]
        if table[p][0] == prior[0]:
            continue
        small_primes.append(p)
        powers = [p**k for k in range(degree + 1)]
        for v in nodes:
            if v < p*p:
                break
            current, multiples = table[v], table[v // p]
            for k, factor in enumerate(powers):
                current[k] -= factor * (multiples[k] - prior[k])
    return table, small_primes


def log_bounds(x, precision):
    """Bound ln(x), rounding the result outward to a common binary grid."""
    if x < 1:
        lo, hi = log_bounds(1 / x, precision)
        return -hi, -lo
    numerator, denominator = x.numerator, x.denominator
    shift = numerator.bit_length() - denominator.bit_length()
    if numerator < denominator << shift:
        shift -= 1
    unit = log_interval(numerator, denominator << shift, precision)
    two = log_interval(2, 1, precision)
    scale = 1 << (4 * precision)
    lo = (unit[0] + shift * two[0]) * scale
    hi = (unit[1] + shift * two[1]) * scale
    return Fraction(lo.__floor__(), scale), Fraction(hi.__ceil__(), scale)


def prime_logs(z, table, degree, precision, *, include_divisors=True):
    """Enclose the sum of ln p and optionally the sum of ln(1+1/p)."""
    theta_lo = theta_hi = base_lo = base_hi = Fraction(0)
    rows = [[(-1)**i * comb(k, i) for i in range(k + 1)] for k in range(degree + 1)]
    upper = z
    while upper >= 2:
        lower = upper // 2
        moments = [a - b for a, b in zip(table[upper], table[lower])]
        count = moments[0]
        if count:
            lo, hi = log_bounds(Fraction(upper), precision)
            theta_lo += count * lo
            theta_hi += count * hi
            if include_divisors:
                lo, hi = log_bounds(Fraction(upper + 1, upper), precision)
                base_lo += count * lo
                base_hi += count * hi

            powers = [upper**k for k in range(degree + 1)]
            for k in range(1, degree + 1):
                # Sum (upper-p)**k exactly before forming its rational weight.
                centered = sum(c * powers[k-i] * moments[i] for i, c in enumerate(rows[k]))
                term = Fraction(centered, k * powers[k])
                theta_lo -= term
                theta_hi -= term
                if include_divisors:
                    difference = term * (1 - Fraction(powers[k], (upper + 1)**k))
                    base_lo += difference
                    base_hi += difference
        upper = lower

    tail = Fraction(z, (degree + 1) * 2**degree)
    if include_divisors:
        return theta_lo - tail, theta_hi, base_lo, base_hi + tail
    return theta_lo - tail, theta_hi, None, None


def gamma_bounds(m, precision):
    """Enclose gamma from a harmonic sum and the Euler--Maclaurin remainder."""
    scale = 1 << (4 * precision)
    lower_sum = Fraction(sum(scale // n for n in range(1, m + 1)), scale)
    lo, hi = log_bounds(Fraction(m), precision)
    center = lower_sum - Fraction(1, 2*m) + Fraction(1, 12*m*m)
    return center - hi - Fraction(1, 120*m**4), center - lo + Fraction(m, scale)


def lcm_log_bounds(z, degree, precision, *, include_divisors=True):
    """Return the count, log L_z bounds and optional odd-divisor bounds."""
    if z == 1:
        zero = Fraction(0)
        divisor = zero if include_divisors else None
        return 0, zero, zero, divisor, divisor
    table, primes = prime_moments(z, degree)
    psi_lo, psi_hi, d_lo, d_hi = prime_logs(
        z, table, degree, precision, include_divisors=include_divisors
    )
    if include_divisors:
        lo, hi = log_bounds(Fraction(3, 2), precision)
        d_lo, d_hi = d_lo - hi, d_hi - lo
    count = table[z][0]
    for p in primes:
        power, extra = p, 0
        while power <= z // p:
            power *= p
            extra += 1
        count += extra
        lo, hi = log_bounds(Fraction(p), precision)
        psi_lo, psi_hi = psi_lo + extra * lo, psi_hi + extra * hi
        if include_divisors and p != 2:
            correction = Fraction(p * (p*power - 1), (p*p-1) * power)
            lo, hi = log_bounds(correction, precision)
            d_lo, d_hi = d_lo + lo, d_hi + hi

    return count, psi_lo, psi_hi, d_lo, d_hi


def approximate_endpoint(z, refinement):
    bits = z.bit_length()
    degree = (4 * bits + 8) * refinement
    precision = (bits + 12) * refinement
    count, psi_lo, psi_hi, d_lo, d_hi = lcm_log_bounds(z, degree, precision)
    s = bits - 1
    j = ((s - 1).bit_length() - 1) // 6
    h_lo, h_hi = log_bounds(Fraction(64), precision)
    ruler_lo = log_bounds(1 + h_lo / (psi_hi + j*h_hi), precision)[0]
    ruler_hi = log_bounds(1 + h_hi / (psi_lo + j*h_lo), precision)[1]
    gamma_lo, gamma_hi = gamma_bounds((isqrt(z - 1) + 1) * refinement, precision)
    constant_lo, constant_hi = log_bounds(Fraction(63, 64 << (s+6*j)), precision)
    lo = constant_lo + d_lo - gamma_hi - log_bounds(ruler_hi, precision)[1]
    hi = constant_hi + d_hi - gamma_lo - log_bounds(ruler_lo, precision)[0]
    return count, j, lo, hi


def endpoint_bounds(z):
    """Return prime-power count, candidate index, and certified bounds on log Q."""
    if type(z) is not int or z < 64:
        raise ValueError("The cutoff must be an integer of at least 64")
    width = Fraction(1, 8 << (z.bit_length() - 1))
    refinement = 1
    while True:
        result = approximate_endpoint(z, refinement)
        if result[3] - result[2] <= width:
            return result
        refinement *= 2


def gamma_at_precision(precision):
    """Apply the digamma expansion at an integer with a rational error bound."""
    terms = max(2, (precision + 3) // 4)
    anchor = 2 * terms
    harmonic = sum(Fraction(1, n) for n in range(1, anchor + 1))
    center = harmonic - Fraction(1, 2 * anchor)
    bernoulli = [Fraction(1)]
    for n in range(1, 2 * terms):
        weighted = sum(comb(n + 1, i) * b for i, b in enumerate(bernoulli))
        bernoulli.append(-weighted / (n + 1))
        if n % 2 == 0:
            center += bernoulli[n] / (n * anchor**n)
    # The first omitted term is below 4*(2*terms/(2*pi*anchor))**(2*terms).
    error = Fraction(1, 16**terms)
    low, high = log_bounds(Fraction(anchor), precision)
    return center - high - error, center - low + error


def absolute_score_bounds(z, frame, accuracy):
    """Enclose log((sigma(n)/n)/(exp(gamma)*log(log(n)))) for n=64**frame*L_z.

    Require n > 5040. The returned interval has width below 2**(-accuracy).
    A strictly positive lower endpoint certifies negative Robin margin.
    """
    if type(z) is not int or z < 1 or type(frame) is not int or frame < 0:
        raise ValueError("Expected a positive cutoff and a nonnegative frame index")
    if type(accuracy) is not int or accuracy < 1:
        raise ValueError("Expected a positive number of accuracy bits")
    if z <= 10 and frame <= 2 and 64**frame * lcm(*range(1, z + 1)) <= 5040:
        raise ValueError("The represented integer must exceed 5040")

    precision = accuracy + z.bit_length() + frame.bit_length() + 16
    _, psi_lo, psi_hi, odd_lo, odd_hi = lcm_log_bounds(z, precision + 4, precision)
    h_lo, h_hi = log_bounds(Fraction(64), precision)
    log_y_lo = log_bounds(psi_lo + frame * h_lo, precision)[0]
    log_y_hi = log_bounds(psi_hi + frame * h_hi, precision)[1]
    ruler_lo = log_bounds(log_y_lo, precision)[0]
    ruler_hi = log_bounds(log_y_hi, precision)[1]

    exponent = z.bit_length() + 6 * frame
    if exponent >= precision + 3:
        # D(2**(exponent-1)) = 2*(1-2**(-exponent)).
        two_lo, two_hi = log_bounds(Fraction(2), precision)
        two_lo -= Fraction(1, 1 << (precision + 2))
    else:
        power = 1 << exponent
        two_lo, two_hi = log_bounds(Fraction(2 * (power - 1), power), precision)
    gamma_lo, gamma_hi = gamma_at_precision(precision)
    low = odd_lo + two_lo - gamma_hi - ruler_hi
    high = odd_hi + two_hi - gamma_lo - ruler_lo
    # Publish short dyadic endpoints. Each rounding loses at most 2**(-accuracy-3).
    scale = 1 << (accuracy + 3)
    low = Fraction((low * scale).__floor__(), scale)
    high = Fraction((high * scale).__ceil__(), scale)
    assert 0 <= high - low < Fraction(1, 1 << accuracy)
    return low, high


def prime_frame_certificate(prime):
    """Return k, bounds on Y=ln(L_(p-1))+k ln(64), and a rational threshold.

    If the upper bound is at most the threshold the score falls at frame k.
    Otherwise the score rises at frame k+1.
    """
    if type(prime) is not int or prime < 13:
        raise ValueError("expected a prime integer of at least 13")
    if any(prime % divisor == 0 for divisor in range(2, isqrt(prime) + 1)):
        raise ValueError(f"{prime} is composite")

    bits = prime.bit_length()
    frame = ((1 + isqrt(prime - 1)) * bits**2 + 199) // 200
    degree = bits + 8
    precision = (prime + frame).bit_length() + 8
    _, psi_lo, psi_hi, _, _ = lcm_log_bounds(
        prime - 1, degree, precision, include_divisors=False
    )
    h_lo, h_hi = log_bounds(Fraction(64), precision)
    log_p_hi = log_bounds(Fraction(prime), precision)[1]

    # The printed sixteenths retain enough separation for either certificate.
    lower = Fraction(((psi_lo + frame * h_lo) * 16).__floor__(), 16)
    upper = Fraction(((psi_hi + frame * h_hi) * 16).__ceil__(), 16)
    log_upper = Fraction((16 * log_p_hi).__ceil__(), 16)
    threshold = prime - log_upper / 2
    assert 0 <= upper - lower < Fraction(1, 4)
    return frame, lower, upper, threshold


def first_at_least(left, stop, meets):
    """Find the first integer satisfying a monotone predicate, or return stop."""
    while left < stop:
        mid = (left + stop) // 2
        if meets(mid):
            stop = mid
        else:
            left = mid + 1
    return left


def isolate_band(s):
    """Return the first possibly and the first certainly descending cutoff.

    Their half-open interval is the single unresolved plateau, if any.
    Cutoffs before the interval ascend, and cutoffs from its end descend.
    """
    if type(s) is not int or s < 6:
        raise ValueError("The bit-length exponent must be an integer of at least 6")
    start = 1 << s
    stop = 2 * start
    left, right = start, stop
    while left < right:
        mid = (left + right) // 2
        count, _, lo, hi = endpoint_bounds(mid)
        if hi < 0:
            left = mid + 1
        elif lo > 0:
            right = mid
        else:
            # Counting prime powers locates both ends even if the true sign is zero.
            first = first_at_least(start, mid, lambda n: endpoint_bounds(n)[0] >= count)
            end = first_at_least(mid + 1, stop, lambda n: endpoint_bounds(n)[0] > count)
            return first, end
    return left, left


def run_examples():
    for cutoff in (361, 367, 4139, 4152, 4153):
        jumps, index, lower, upper = endpoint_bounds(cutoff)
        # Integer endpoints in millionths, rounded outward.
        left = (lower * 10**6).__floor__()
        right = (upper * 10**6).__ceil__()
        print(f"{cutoff}: {jumps} prime powers, j={index}, 10^6 log Q in [{left}, {right}]")
    for exponent in (8, 12):
        first, end = isolate_band(exponent)
        print(f"Band 2^{exponent}: first possible descent {first}, first certain descent {end}")

    for cutoff, frame, accuracy in ((4153, 0, 36), (4153, 1, 36), (64, 2**127, 40)):
        low, high = absolute_score_bounds(cutoff, frame, accuracy)
        scale = 1 << (accuracy + 3)
        assert high < 0
        print(f"Cutoff {cutoff}, frame {frame}: absolute score in "
              f"[{low * scale}, {high * scale}] / 2^{accuracy + 3}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command")
    reader = commands.add_parser("prime-frame", help="certify a prime-cutoff score change")
    reader.add_argument("prime", type=int, help="a prime integer of at least 13")
    args = parser.parse_args()
    if args.command == "prime-frame":
        try:
            frame, lower, upper, threshold = prime_frame_certificate(args.prime)
        except ValueError as error:
            reader.error(str(error))
        print(f"p={args.prime}, k={frame}, Y in [{lower}, {upper}], threshold={threshold}")
        if upper <= threshold:
            print(f"REJECT: the score strictly decreases at frame {frame}.")
        else:
            print(f"ACCEPT: the score strictly increases at frame {frame + 1}.")
    else:
        run_examples()
