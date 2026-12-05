"""Certify the earliest-frame readouts in §§22.4, 30.12 and 39.11 with Arb."""

from fractions import Fraction
from math import isqrt

from flint import acb, arb, ctx, fmpz


def odd_primes_up_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            start = p * p
            sieve[start::p] = bytes(1 + (limit - start) // p)
    return [p for p in range(3, limit + 1, 2) if sieve[p]]


def certify_endpoint():
    q = 3**292
    base_log = arb(64).log()
    euler_factor = arb.const_euler().exp()
    x = arb(q).log() / base_log
    divisor_ratio = arb(3 * q - 1) / (2 * q)
    threshold = 63 * x * divisor_ratio / (64 * euler_factor)
    representative = arb(1279) / 20
    assert 64**77 <= q < 2 * 64**77
    assert threshold <= representative <= threshold * (1 + arb(1) / q.bit_length())
    assert 1 < representative < 64

    def increment(k):
        scale_change = euler_factor * (1 / (x + k)).log1p()
        return scale_change - 63 * divisor_ratio / 64**(k + 1)

    loss = -increment(1)
    bound = euler_factor * (arb(3) / 2) / (x * (x + arb(3) / 2))
    assert increment(0) < 0 and loss > 0 and increment(2) > 0
    assert arb("0.00042106960136") < loss < arb("0.00042106960138")
    assert arb("0.00044046076398") < bound < arb("0.00044046076400")
    print("depth 77, predicted frame 1, minimum frame 2")
    print("excess margin / upper bound:", loss, "/", bound)


def certify_sampling():
    prime_limit = 100_000
    complex_limit = 10_000
    frequency = 2 * arb.pi() / arb(2).log()
    harmonic_product = acb(1)
    inverse_moments = {s: arb(1) for s in (1, 3, 5)}
    omitted_mass = arb(0)
    for p in odd_primes_up_to(prime_limit):
        reciprocal = arb(1) / p
        weight = arb(1)
        divisor_ratio = arb(0)
        local_harmonic = acb(0)
        local_moments = {s: arb(0) for s in inverse_moments}
        prime_power = 1
        while prime_power < 2**80:
            divisor_ratio += weight
            mass = (1 - reciprocal) * weight
            if p <= complex_limit:
                local_harmonic += mass * acb(0, frequency * divisor_ratio.log()).exp()
            for s in local_moments:
                local_moments[s] += mass / divisor_ratio**s
            weight *= reciprocal
            prime_power *= p
        omitted_mass += weight
        if p <= complex_limit:
            harmonic_product *= local_harmonic
        for s in inverse_moments:
            inverse_moments[s] *= local_moments[s]

    # For p > limit, E[log D(p^V)] <= 1/(p(p-1)). All local
    # factors have modulus <= 1, so absolute errors add in a product.
    harmonic_error = omitted_mass + frequency / complex_limit
    density_factor = 1 / (1 + frequency**2).sqrt()
    lower = density_factor * (abs(harmonic_product) - harmonic_error)
    upper = density_factor * (abs(harmonic_product) + harmonic_error)
    assert arb("0.02824") < lower and upper < arb("0.02845")
    print("sixth Fourier coefficient modulus between", lower, "and", upper)

    # Expand atanh(epsilon / D) for the length of the ambiguous arc.
    epsilon = arb(1) / 128
    partial = arb(0)
    error = epsilon**7 / (7 * (1 - epsilon**2))
    for s, moment in inverse_moments.items():
        coefficient = epsilon**s / s
        partial += coefficient * moment
        error += coefficient * (omitted_mass + arb(s) / prime_limit)
    factor = 2 / arb(64).log()
    lower = 1 - factor * (partial + error)
    upper = 1 - factor * (partial - error)
    assert arb("0.99685371") < lower and upper < arb("0.99685379")
    print("error-robust success weight between", lower, "and", upper)


def ray_pair(u, v):
    """Give f(infinity), its dyadic coefficient and f(k)-f(infinity)."""
    def factors(n):
        power_of_two = n & -n
        odd = n // power_of_two
        saturation = Fraction(2 * int(fmpz(odd).divisor_sigma(1)), odd)
        return saturation, saturation / (2 * power_of_two)

    h_u, d_u = factors(u)
    h_v, d_v = factors(v)
    limit = h_u - h_v
    d = d_v - d_u
    base = arb(64).log()
    y = arb(u).log() / base
    difference = (arb(v - u) / u).log1p() / base
    coefficient = arb(d.numerator) / d.denominator
    euler_factor = arb.const_euler().exp()

    def excess(k):
        return euler_factor * (difference / (k + y)).log1p() + coefficient * (arb(1) / 64)**k

    return limit, d, excess


def certify_distinguishing_frames():
    # Gate triples (1,25,15), (1,25,16) and (1,25,45) share a sentinel prefix.
    prefix = (64 + 1) * 64 + 25
    u, v, w = [64 * prefix + digit for digit in (15, 16, 45)]
    assert (u, v, w) == (267855, 267856, 267885)
    limit, _, excess = ray_pair(u, v)
    limit_ball = arb(limit.numerator) / limit.denominator
    values = {k: limit_ball + excess(k) for k in (0, 4, 5, 6)}
    def raw_margin(n):
        return arb.const_euler().exp() * arb(n).log().log() - arb(fmpz(n).divisor_sigma(1)) / n

    for k, value in values.items():
        assert value.overlaps(raw_margin(v * 64**k) - raw_margin(u * 64**k))
    threshold = arb("1.65845719")
    assert values[4] < threshold < values[5] and values[6] < threshold
    assert abs(values[0]) < threshold and abs(limit_ball) < threshold
    # For 0 <= x the scaled first difference has the form const - T(x),
    # where T strictly increases. Thus no earlier or later frame crosses.
    print("Only frame 5 separates at 2*delta = 1.65845719:",
          *(values[k].str(15) for k in (4, 5, 6)))

    limit, d, excess = ray_pair(v, w)
    limit_ball = arb(limit.numerator) / limit.denominator
    assert limit < 0 and d > 0
    for p, expected in ((24, 775), (40, 50977412), (60, 53453693183750)):
        epsilon = arb(2)**-p
        assert abs(limit_ball + excess(0)) < -limit_ball - epsilon
        # f decreases strictly to its negative limit, so the first crossing
        # of |f(k)| > |limit|-epsilon occurs when excess(k) < epsilon.
        low, high = 0, 1
        while excess(high) > epsilon:
            low, high = high, high * 2
        assert excess(high) < epsilon
        while high - low > 1:
            mid = (low + high) // 2
            value = excess(mid)
            if value < epsilon:
                high = mid
            else:
                assert value > epsilon
                low = mid
        assert high == expected and excess(low) > epsilon > excess(high)
        print(f"p={p}, first strictly separating frame {high}")


def certify_layer_transition():
    euler_factor = arb.const_euler().exp()
    for depth, last in ((23, 2), (24, 3)):
        u = 64**depth
        target = euler_factor / (6 * depth)
        # H(q) is bounded by P/phi(P) for the largest primorial P <= 4u.
        primorial = 2
        euler_product = Fraction(2)
        for prime in odd_primes_up_to(200):
            if primorial * prime > 4 * u:
                break
            primorial *= prime
            euler_product *= Fraction(prime, prime - 1)
        else:
            raise AssertionError("primorial needs the next prime")
        cap = arb(euler_product.numerator) / euler_product.denominator
        upper = euler_factor * (arb(1) / (6 * (depth + last))).log1p() + cap / (2 * 64**last)
        assert upper < target

        if depth == 23:
            odd_lcm = 3**2 * 5 * 7 * 11
            multiple = (2 * u - 1) // odd_lcm
            v = odd_lcm * (multiple if multiple % 2 else multiple - 1)
            assert upper / target < arb("0.99713")
        else:
            v = 44600888556964893401705281030205912338300875
        assert u < v < 2 * u and v % 2
        limit, d, excess = ray_pair(u, v)
        # f(0)<0 and d>0 make |f(k)| strictly increasing to |limit|.
        assert d > 0 and arb(limit.numerator) / limit.denominator + excess(0) < 0
        lower = excess(last - 1)
        assert lower > target
        if depth == 24:
            assert lower / target > arb("1.00010906")
        print(f"depth {depth}, smallest uniform final frame {last}, ratios to target",
              (lower / target).str(12), (upper / target).str(12))


if __name__ == "__main__":
    ctx.prec = 192
    certify_endpoint()
    certify_sampling()
    with ctx.workprec(220):
        certify_distinguishing_frames()
        certify_layer_transition()
