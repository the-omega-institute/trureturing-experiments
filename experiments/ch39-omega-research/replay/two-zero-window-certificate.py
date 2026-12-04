"""Replay the two-zero window in Omega Unification C.8 with mpmath 1.3.0."""

from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, isqrt

from mpmath import iv

# Run with: python3 two-zero-window-certificate.py

iv.dps = 38
N = 128
ORDER = 16
LOGS = [None] + [iv.log(iv.mpf(n)) for n in range(1, N + 1)]

# Euler–Maclaurin remainder on the rectangles, and in radius-1/8 disks
# about the stationary-point probes: Re(s)>0 and |s+j|<150 for j<32.
ZETA_ERROR = Fraction(4 * 150**32, 6**32 * 31 * N**31)


def interval(value):
    value = Fraction(value)
    return iv.mpf(value.numerator) / value.denominator


def even_bernoulli_numbers():
    numbers = [Fraction(1)]
    for n in range(1, 2 * ORDER + 1):
        numbers.append(-sum(comb(n + 1, j) * b for j, b in enumerate(numbers)) / (n + 1))
    return [interval(b) for b in numbers[2::2]]


BERNOULLI = even_bernoulli_numbers()


def radius(error):
    bound = interval(error)
    return iv.mpf([-bound.b, bound.b])


def strict_sign(value):
    if value.a > 0:
        return 1
    if value.b < 0:
        return -1
    return 0


def zeta_em(s, derivative=False):
    """Return a complex box for zeta and optionally its first derivative."""
    value = iv.mpc(1)
    slope = iv.mpc(0)
    for log_n in LOGS[2:N]:
        term = iv.exp(-s * log_n)
        value += term
        if derivative:
            slope -= log_n * term

    log_n = LOGS[N]
    step = iv.mpf(1) / N**2
    power = iv.exp(-s * log_n)
    pole = N * power / (s - 1)
    value += pole + power / 2
    if derivative:
        slope -= pole / (s - 1) + log_n * (pole + power / 2)

    power /= N
    rising = s
    rising_slope = iv.mpc(1)
    for k, bernoulli in enumerate(BERNOULLI, 1):
        coefficient = bernoulli / factorial(2 * k)
        value += coefficient * rising * power
        if derivative:
            slope += coefficient * (rising_slope - rising * log_n) * power
        if k != ORDER:
            left = s + 2 * k - 1
            right = left + 1
            if derivative:
                rising_slope = rising_slope * left * right + rising * (left + right)
            rising *= left * right
            power *= step

    error = radius(ZETA_ERROR)
    value += iv.mpc(error, error)
    if derivative:
        error = radius(8 * ZETA_ERROR)
        return value, slope + iv.mpc(error, error)
    return value


def winding(function, low, high, depth_limit=24):
    """Count crossings of the positive real ray on a rectangle oriented CCW."""
    def point(p):
        return iv.mpc(interval(p[0]), interval(p[1]))

    @lru_cache(maxsize=None)
    def imag_sign(p):
        return strict_sign(function(point(p)).imag)

    def edge(start, end, depth):
        a, b = point(start), point(end)
        real = iv.mpf([min(a.real.a, b.real.a), max(a.real.b, b.real.b)])
        imag = iv.mpf([min(a.imag.a, b.imag.a), max(a.imag.b, b.imag.b)])
        box = function(iv.mpc(real, imag))
        if strict_sign(box.imag) or box.real.b < 0:
            return 0, 1
        if box.real.a > 0:
            before, after = imag_sign(start), imag_sign(end)
            if before and after:
                return (after - before) // 2, 1
        if depth == depth_limit:
            raise ValueError("could not certify an edge segment")
        middle = tuple((x + y) / 2 for x, y in zip(start, end))
        left, n_left = edge(start, middle, depth + 1)
        right, n_right = edge(middle, end, depth + 1)
        return left + right, n_left + n_right

    left, right = Fraction(1, 4), Fraction(3, 4)
    corners = [(left, low), (right, low), (right, high), (left, high)]
    crossings, counts = zip(*(edge(a, b, 0) for a, b in zip(corners, corners[1:] + corners[:1])))
    return crossings, counts


def archimedean(s):
    """Logarithmic derivative of s(s-1) pi^(-s/2) Gamma(s/2)/2."""
    z = s / 2
    shift = 32
    w = z + shift
    psi = iv.log(w) - 1 / (2 * w)
    for k, bernoulli in enumerate(BERNOULLI, 1):
        psi -= bernoulli / (2 * k * w**(2 * k))
    # Differentiate the periodic-Bernoulli integral for log Gamma.
    bound = Fraction(4 * factorial(2 * ORDER - 1), (6 * shift)**(2 * ORDER))
    error = radius(bound)
    psi += iv.mpc(error, error)
    for j in range(shift):
        psi -= 1 / (z + j)
    return 1 / s + 1 / (s - 1) - iv.log(iv.pi) / 2 + psi / 2


def prime_readings(centers, cutoff):
    sieve = bytearray(b"\1") * (cutoff + 1)
    for p in range(2, isqrt(cutoff) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((cutoff - p*p) // p + 1)
    sums = [iv.mpf(0) for _ in centers]
    count = 0
    sigma = interval("1.25")
    for p in range(2, cutoff + 1):
        if sieve[p]:
            log_p = iv.log(iv.mpf(p))
            power, k = p, 1
            while power <= cutoff:
                log_power = k * log_p
                amplitude = log_p * iv.exp(-sigma * log_power)
                for j, center in enumerate(centers):
                    sums[j] += amplitude * iv.cos(center * log_power)
                count += 1
                power *= p
                k += 1
    return sums, count


def require(test, message):
    if not test:
        raise ValueError(message)


def main():
    first = (Fraction("111.029"), Fraction("111.030"))
    second = (Fraction("111.874"), Fraction("111.875"))
    stationary = (Fraction("111.372723"), Fraction("111.372724"))
    exterior = (Fraction(114), Fraction(115))
    windows = [
        ("111.02", "111.88", (0, 1, 0, 1)),
        (*first, (0, 0, 1, 0)),
        (*second, (1, 0, 0, 0)),
        (*exterior, (0, 1, 0, 0)),
        ("14", "22", (0, 1, 0, 1)),
        ("14.134", "14.135", (1, 0, 0, 0)),
        ("21.022", "21.023", (0, 0, 1, 0)),
    ]
    for low, high, expected in windows:
        crossings, pieces = winding(zeta_em, Fraction(low), Fraction(high))
        require(crossings == expected, "unexpected signed crossings")
        print(float(Fraction(low)),
              float(Fraction(high)), crossings, pieces, flush=True)

    left = second[0] - first[1]
    right = second[1] - first[0]
    require((left**2, right**2) == (Fraction(44521, 62500), Fraction(178929, 250000)),
            "unexpected squared-gap bounds")

    require(first[1] < stationary[0] < stationary[1] < second[0],
            "stationary bracket must lie between the root brackets")
    for height, expected in zip(stationary, (1, -1)):
        s = iv.mpc(interval("0.5"), interval(height))
        value, slope = zeta_em(s, derivative=True)
        log_abs_slope = -(slope / value + archimedean(s)).imag
        require(strict_sign(log_abs_slope) == expected, "stationary point not bracketed")
        print(float(height), "log |xi| slope", log_abs_slope)

    h = Fraction(3, 4)
    c1, c2 = Fraction("111.45"), Fraction("111.375")
    d1, d2 = Fraction(1, 400), Fraction(1, 200)
    for a, b in zip(first, second):
        require(abs(c1 - (a + b) / 2) <= d1, "centroid outside bracket")
    for endpoint in stationary:
        require(abs(c2 - endpoint) < d2, "stationary point outside bracket")

    def deficit_term(x):
        return x*x / (h * (h*h + x*x))

    deficit_lower = deficit_term(stationary[0] - first[1]) + deficit_term(second[0] - stationary[1])
    deficit_upper = deficit_term(stationary[1] - first[0]) + deficit_term(second[1] - stationary[0])
    require(Fraction("0.642") < deficit_lower < deficit_upper < Fraction("0.645"),
            "direct deficit outside enclosure")
    print("Direct deficit bounds", float(deficit_lower), float(deficit_upper))

    cutoff = 2**18
    sums, count = prime_readings([interval(c1), interval(c2)], cutoff)
    require(count == 23150, "unexpected number of prime powers")
    tail = 2 * iv.log(iv.mpf(2)) * iv.mpf(cutoff)**interval("-0.25") / (1 - iv.mpf(2)**interval("-0.25"))
    require(tail.b < interval("0.385071").a, "prime tail exceeds bound")
    for center, total, low, high, q_max in [
        (c1, sums[0], "-0.867193", "-0.867192", "2.691"),
        (c2, sums[1], "-0.863730", "-0.863729", "2.688"),
    ]:
        require(total.a > interval(low).b and total.b < interval(high).a,
                "prime sum outside its enclosure")
        background = archimedean(iv.mpc(interval(Fraction(1, 2) + h), interval(center))).real
        require(background.b < interval("1.438").a, "archimedean background exceeds bound")
        total_upper = (background - total + tail).b
        require(total_upper < interval(q_max).a, "Q exceeds bound")
        print(center, count, "prime sum", total, "tail <=", tail.b, "Q <=", total_upper)

    b1 = h / (h*h + (exterior[1] - c1)**2)
    b2 = h / (h*h + (exterior[1] - c2)**2)
    centroid_gap = 2*h**3 * (2/h - Fraction("2.691") + b1 - 2*d1*d1/h**3)
    stationary_deficit = 2/h - Fraction("2.688") + b2 - Fraction(7, 3)*d2
    require(centroid_gap == Fraction(11590063, 421280000), "centroid bound changed")
    require(stationary_deficit == Fraction(19059, 877000) > Fraction(1, 50),
            "stationary bound changed")
    cayley_error = sum((b - a) / 2 / (a*a + Fraction(1, 4)) for a, b in (first, second))
    require(cayley_error < Fraction("0.000000081"), "Cayley error exceeds bound")
    print("D >", centroid_gap, "E >", stationary_deficit, "Cayley error < 8.1e-8")


if __name__ == "__main__":
    main()
