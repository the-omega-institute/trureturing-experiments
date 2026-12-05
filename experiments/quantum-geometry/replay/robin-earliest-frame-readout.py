"""Certify the earliest-frame readouts in §§22.4 and 39.11 with Arb."""

from math import isqrt

from flint import acb, arb, ctx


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


if __name__ == "__main__":
    ctx.prec = 192
    certify_endpoint()
    certify_sampling()
