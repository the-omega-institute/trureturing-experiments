"""Verify the first sentinel length admitting two different minima two frames apart.

Run: python3 experiments/quantum-geometry/replay/robin-first-two-frame-gap.py
All logarithms have directed integer bounds. D denotes sigma(n)/n.
"""

from fractions import Fraction
from math import isqrt, prod

SCALE = 10**20
LAST_SHORT = 43_961
PRICE = 2_213_539
PRIME_LIMIT = 200_000
C_LOW = Fraction(178107, 100000)
C_HIGH = Fraction(1781073, 1000000)


def odd_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            count = (limit - p * p) // p + 1
            sieve[p * p :: p] = bytes(count)
    return [p for p in range(3, limit + 1, 2) if sieve[p]]


def atanh_log_lower(n, d):
    """Lower bound on SCALE * 2 atanh(n/d), with error below 100 units."""
    assert 0 <= 3 * n <= d
    power = SCALE * n // d
    total = 0
    for j in range(24):
        total += 2 * power // (2 * j + 1)
        power = power * n * n // (d * d)
    # Each power loses at most 1/(1 - 1/9) units. The omitted series
    # costs less than 2*SCALE / (49 * 3**49 * (1 - 1/9)) < 1 unit.
    return total


LN2 = atanh_log_lower(1, 3)


def log_bounds(n, d=1):
    """Enclose SCALE * ln(n/d) for n/d >= 1."""
    assert n >= d > 0
    e = n.bit_length() - d.bit_length()
    if n < d << e:
        e -= 1
    base = d << e
    lower = e * LN2 + atanh_log_lower(n - base, n + base)
    return lower, lower + 100 * (e + 1)


def certify_euler_constant():
    m = 2**21
    harmonic = sum(SCALE // i for i in range(1, m + 1))
    # H_m - ln(m+1) < gamma < H_m - ln(m).
    gamma_low = harmonic - log_bounds(m + 1)[1]
    gamma_high = harmonic + m - log_bounds(m)[0]
    assert log_bounds(C_LOW.numerator, C_LOW.denominator)[1] < gamma_low
    assert gamma_high < log_bounds(C_HIGH.numerator, C_HIGH.denominator)[0]


def certify_price(primes):
    """Price bound on D(n) for every odd n < 2**(6*LAST_SHORT+1)."""
    score = (6 * LAST_SHORT + 1) * (LN2 + 100)
    # For p >= PRIME_LIMIT, PRICE*ln(1+1/p) < PRICE/p < ln(p).
    assert PRICE * SCALE < PRIME_LIMIT * log_bounds(PRIME_LIMIT)[0]
    for p in primes:
        log_p = log_bounds(p)[0]
        a = p
        while True:
            # Moving from exponent j-1 to j multiplies D by 1+1/a,
            # where a = p + ... + p**j.
            gain = PRICE * (atanh_log_lower(1, 2 * a + 1) + 100) - log_p
            if gain <= 0:
                break
            score += gain
            a = p * (a + 1)
    ceiling = Fraction(10788357, 1000000)
    assert score < PRICE * log_bounds(ceiling.numerator, ceiling.denominator)[0]
    return ceiling


def euler_product_bound(primes, t, skip_seven):
    """Upper bound on D for odd cores below 2*64**t with the allowed primes."""
    limit = 2 * 64**t
    product = 1
    bound = SCALE
    for prime in primes:
        if skip_seven and prime == 7:
            continue
        if product * prime >= limit:
            return Fraction(bound, SCALE)
        product *= prime
        bound = (bound * prime + prime - 2) // (prime - 1)
    raise ValueError("The sieve must reach the first excluded prime")


def exclude_shorter(primes, ceiling):
    # A gap of at least two requires d_slow/d_fast >
    # 64 * 2**(a_slow-a_fast) * (t+j)/(t+j+5/3).
    offset = Fraction(5, 3)
    for first, last in [(2, 16), (17, 100), (101, 5000)]:
        no_seven = euler_product_bound(primes, last, skip_seven=True)
        # If the common residue is zero, the fast odd core includes a factor 7.
        with_seven = Fraction(7, 8) * euler_product_bound(primes, last, skip_seven=False)
        assert max(no_seven, with_seven) < 8 * first / (first + offset)

    # For 5000<t<=LAST_SHORT the price bound excludes valuation differences <=2.
    assert ceiling < 16 * 5000 / (5000 + offset)
    # The remaining difference of 3 requires a last nonzero slot {0,i}.
    # Thus E=2**(a_slow+6*j) has exponent congruent to 0, 1 or 2 modulo 6.
    # The eight-frame theorem supplies j<=8. The two increment signs force
    # E strictly between these bounds, so only 4096 is possible and j<=2.
    assert 256 < Fraction(63 * 5000, 512) / C_HIGH
    assert 63 * ceiling * (LAST_SHORT + 8 + offset) / (4096 * C_LOW) < 8192
    assert [2**e for e in range(9, 13) if e % 6 <= 2] == [4096]
    needed = C_LOW * 64**4 / (63 * (LAST_SHORT + 2 + offset))
    assert ceiling < needed


def increment_sign(n, k, odd_low, odd_high):
    # Split off low bits before taking logs of the witness address.
    shift = max(0, n.bit_length() - 48)
    prefix = n >> shift
    ln_low = shift * LN2 + log_bounds(prefix)[0]
    ln_high = shift * (LN2 + 100) + log_bounds(prefix + 1)[1]
    r_low = Fraction(ln_low, 6 * (LN2 + 100)) + k
    r_high = Fraction(ln_high, 6 * LN2) + k
    # H_k = C*ln(1+1/r). The divisor increment is B_k.
    low = log_bounds(r_high.numerator + r_high.denominator, r_high.numerator)[0]
    high = log_bounds(r_low.numerator + r_low.denominator, r_low.numerator)[1]
    factor = Fraction(63, 64 ** (k + 1) * (n & -n))
    if C_HIGH * high / SCALE < factor * odd_low:
        return -1
    assert C_LOW * low / SCALE > factor * odd_high
    return 1


def certify_witness(primes):
    t = LAST_SHORT + 1
    layers = (182687, 587, 79, 23, 13, 7, 7, 5, 3, 3, 3, 3)
    powers = []
    d_low = d_high = SCALE
    for p in primes:
        if p > layers[0]:
            break
        exponent = sum(p <= stop for stop in layers)
        powers.append(p**exponent)
        # u=205*M adds a copy each of 5 and 41.
        u_power = p ** (exponent + (p in (5, 41)))
        sigma = (p * u_power - 1) // (p - 1)
        d_low = d_low * sigma // u_power
        d_high = (d_high * sigma + u_power - 1) // u_power
    u = 205 * prod(powers)
    v = u + 7
    assert 64**t <= u < v < 2 * 64**t
    assert u // 64 == v // 64 and (u % 64, v % 64) == (1, 8)
    w, remainder = divmod(v, 56)
    # All odd primes <=182687 divide u, so any of them dividing w must
    # divide 7. Check the remaining primes 2 and 7 directly.
    assert remainder == 0 and w % 2 and w % 7
    assert w < 182688**17000
    # (1-1/182687)**17000 >= 1-17000/182687 > 9/10.
    assert 10 * (182687 - 17000) > 9 * 182687
    u_bounds = (Fraction(d_low, SCALE), Fraction(d_high, SCALE))
    v_bounds = (Fraction(8, 7), Fraction(80, 63))
    # B_k/H_k strictly decreases along each ray, so these transitions
    # give the first global minima, including all earlier k.
    assert [increment_sign(u, k, *u_bounds) for k in (3, 4)] == [-1, 1]
    assert [increment_sign(v, k, *v_bounds) for k in (1, 2)] == [-1, 1]
    print(f"first length = {t}, final codes = (1, 8), J(u) = 4, J(v) = 2")


def main():
    primes = odd_primes(PRIME_LIMIT)
    certify_euler_constant()
    ceiling = certify_price(primes)
    exclude_shorter(primes, ceiling)
    print(f"All lengths through {LAST_SHORT} excluded")
    certify_witness(primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled to verify the bounds")
    main()
