"""Enclose the shrinking-arc fidelity coefficient using prime powers and the RH input."""

from math import comb, factorial, isqrt

from flint import arb, arb_series, ctx, fmpq


def prime_powers(limit):
    """Yield log(p) and p**m once per prime power at most limit."""
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p)//p + 1)
    for p in range(2, limit + 1):
        if sieve[p]:
            logp = arb(p).log()
            power = p
            while power <= limit:
                yield logp, power
                power *= p


def shifted_resolvent(degree, limit):
    # H(16-y) = sum B[j] y**j.  Evaluate the archimedean term by
    # differentiating -log(s*(s-1)*Gamma(s/2)*pi**(-s/2)) in y.
    root = arb_series([16, -1]).sqrt()
    s = root + arb(1)/2
    log_factor = (s * (s-1)).log() + (s/2).lgamma() - s*arb.pi().log()/2
    prime_sum = arb_series([0])
    count = 0
    for logp, power in prime_powers(limit):
        prime_sum += logp * (-s*arb(power).log()).exp()
        count += 1
    finite = -log_factor.derivative() - prime_sum/(2*root)

    # On |y| <= 8, Re(sqrt(16-y)) >= sqrt(8).  The omitted prime
    # powers are bounded by the decreasing integral of log(t)/t**sigma.
    radius = arb(8)
    sigma = arb(1)/2 + radius.sqrt()
    n = arb(limit)
    integral = n**(1-sigma) * (n.log()/(sigma-1) + 1/(sigma-1)**2)
    error = integral/(2*radius.sqrt())
    return [finite[j] + arb(0, error/radius**j) for j in range(degree+1)], count


def harmonic_weight(k):
    # zeta(2k+2)/(2*pi**2) from the exact Bernoulli number.
    m = 2*k+2
    return abs(arb(fmpq.bernoulli(m))) * 2**(m-2) * arb.pi()**(m-2)/factorial(m)


def resolvent_bounds(limit, degree):
    """Bound the shifted coefficients, their uniform remainder, and H(0)."""
    ctx.prec, ctx.cap = 192, degree+2
    moments, count = shifted_resolvent(degree, limit)
    # Positivity on the RH line bounds each reciprocal gamma-shift
    # by sqrt(sum 1/(gamma**2+16)**2).  This also bounds the uniform
    # Taylor tail over 0 <= z <= 16 without a first-zero input.
    ratio = 16*moments[1].sqrt()
    assert 0 < ratio < arb("0.092")
    tail = moments[0]*ratio**(degree+1)/(1-ratio)
    remainder = arb(0).union(tail)
    mass = sum(value * 16**j for j, value in enumerate(moments)) + remainder
    return moments, remainder, mass, ratio, count


def harmonic_mean(moments, remainder, mass, offset=0):
    """Sum H(A²/(4n²)) / (2π² H(0) n^(2+2*offset)) on positive integers."""
    quarter_rate_squared = 1/(4*mass)
    assert quarter_rate_squared > 0 and quarter_rate_squared < 16

    weights = [harmonic_weight(k+offset) for k in range(len(moments))]
    numerator = arb(0)
    for j, value in enumerate(moments):
        integral = sum(comb(j,k)*16**(j-k)*(-quarter_rate_squared)**k*weights[k]
                       for k in range(j+1))
        numerator += value*integral
    return (numerator + weights[0]*remainder)/mass


def certify(limit, degree, expected_count, lower, upper):
    moments, remainder, mass, ratio, count = resolvent_bounds(limit, degree)
    coefficient = harmonic_mean(moments, remainder, mass)
    assert count == expected_count
    assert arb(lower) < coefficient < arb(upper)
    print(f"{count} prime powers, cutoff {limit}, degree {degree}")
    print('uniform ratio:', ratio)
    print('inverse-square mass:', mass)
    print(f"{lower} < C < {upper}")
    return coefficient


if __name__ == '__main__':
    coarse = certify(2**17, 8, 12370, "0.08241471963", "0.08241472488")
    fine = certify(2**20, 10, 82267, "0.08241472216", "0.08241472235")
    assert coarse.contains(fine)
