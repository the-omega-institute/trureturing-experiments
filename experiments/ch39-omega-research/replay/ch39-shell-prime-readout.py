"""Compute a three-spinor shell contrast from prime powers and from the xi jet."""
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx, fmpq, fmpq_poly


def prime_powers(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            start = p*p
            sieve[start::p] = bytes((limit - start)//p + 1)
    values = []
    for p in range(2, limit + 1):
        if sieve[p]:
            power = p
            log_p = arb(p).log()
            while power <= limit:
                values.append((arb(power).log(), log_p))
                power *= p
    return values


def tail(sigma, limit, k):
    n = k + 1
    log_n = arb(limit).log()
    assert log_n * sigma > n
    integral = sum(factorial(n) * log_n**(n-j) /
                   (factorial(n-j) * (sigma-1)**j) for j in range(n+1))
    return arb(limit)**(1-sigma) * integral / ((sigma-1)*factorial(k))


def resolvent(scale, powers, limit, order):
    sigma = arb(1)/2 + scale
    assert sigma > 1
    s = arb_series([sigma, 1], prec=order+2)
    arch = 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).lgamma().derivative()
    jets = [arb(0) for _ in range(order+1)]
    for log_n, log_p in powers:
        value = -log_p * (-sigma * log_n).exp()
        for k in range(order+1):
            jets[k] += value
            value *= -log_n/(k+1)
    for k in range(order+1):
        jets[k] += arch[k] + arb(0, tail(sigma, limit, k).abs_upper())
    root = arb_series([scale**2, 1], prec=order+1).sqrt()
    return sum(j*(root-scale)**k for k,j in enumerate(jets)) / (2*root)


def spectral_resolvent(scale, family, order):
    s = arb_series([arb(1)/2 + scale, 1], prec=order+2)
    xi = family["xi"](s)
    log_derivative = xi.derivative()/xi
    root = arb_series([scale**2, 1], prec=order+1).sqrt()
    return sum(log_derivative[k]*(root-scale)**k for k in range(order+1)) / (2*root)


def contrast(scale, get):
    z = scale**2
    main = get(scale, 2)
    return (443*main[0]/14400 - 43*z*main[1]/1800 +
            29*z**2*main[2]/225 - 99*get(scale/3, 0)[0]/1600)


def check_partial_fractions():
    x = fmpq_poly([0, 1])
    groups = (x, x+1, (x+1)**2, (x+1)**3, x+fmpq(1, 9))
    coeffs = (fmpq(7, 225), fmpq(443, 14400), fmpq(43, 1800),
              fmpq(29, 225), fmpq(-99, 1600))
    denominator = x*(1+x)**3*(9*x+1)
    numerator = fmpq_poly()
    for factor, coefficient in zip(groups, coeffs, strict=True):
        quotient, remainder = divmod(denominator, factor)
        assert not remainder
        numerator += quotient*coefficient
    assert numerator == x**2 + fmpq(7, 225)


def shell(occupancy):
    return occupancy**2 * ((1-occupancy)**2 + 7*occupancy**2/225) / (9-8*occupancy)


def certify(directory):
    ctx.prec, ctx.cap = 192, 6
    check_partial_fractions()
    limit = 50000
    powers = prime_powers(limit)
    family = run_path(str(directory / "ch39-six-of-seven-arrival-times.py"))
    centre = family["xi"](arb_series([arb(1)/2, 1], prec=3))
    mass = centre[2]/centre[0]
    heights = [h.imag for h in acb.zeta_zeros(1, 300)]
    weights = [1/(mass*h**2) for h in heights]
    tail_mass = 1 - sum(weights)
    assert tail_mass > 0
    by_prime, by_xi = [], []
    for a in (6, 9, 12):
        scale = arb(a)
        prime = contrast(scale, lambda x,k: resolvent(x, powers, limit, k))
        spectral = contrast(scale, lambda x,k: spectral_resolvent(x, family, k))
        assert prime.contains(spectral)
        # The first 300 ordinates give a separate check directly in the shell model.
        s = [scale**2/(h**2+scale**2) for h in heights]
        prefix = sum(w*shell(y) for w,y in zip(weights,s,strict=True))
        tail_bound = tail_mass * s[-1]**2 * (1+arb(7)/225)/(9-8*s[-1])
        reference = arb(7)/225 + spectral/mass
        assert 0 < reference - prefix < tail_bound
        by_prime.append(prime)
        by_xi.append(spectral)
        print("scale", a, "mean gap / c from xi", (2*(arb(7)/225 + spectral/mass)).str(14))
    for source, vals in (("primes", by_prime), ("xi", by_xi)):
        ratio = (vals[2]-vals[1])/(vals[1]-vals[0])
        assert arb("1.227") < ratio < arb("1.229")
        if source == "xi":
            assert arb("1.227798413688") < ratio < arb("1.227798413690")
        print(source, "three-scale contrast ratio", ratio.str(15))


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
