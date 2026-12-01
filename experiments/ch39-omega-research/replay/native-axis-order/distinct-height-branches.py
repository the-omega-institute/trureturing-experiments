"""Count distinct native heights and certify the first six dyadic branch towers."""
from math import isqrt

from flint import acb, acb_series, arb, ctx, dirichlet_char


def sieve(limit):
    primes = bytearray([1]) * (limit + 1)
    primes[0:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if primes[p]:
            size = (limit - p*p) // p + 1
            primes[p*p::p] = bytes(size)
    return primes


def verify():
    ctx.prec = 128
    limit = 10**6
    primes = sieve(limit)
    admissible = bytearray([1]) * (limit+1)
    partial = arb(1)
    for p in range(2, limit+1):
        if primes[p]:
            if p % 4 == 1:
                partial /= 1 - arb(1)/(p*p)
            else:
                admissible[::p] = bytes(limit//p+1)
    lower = partial.sqrt() / arb.pi()
    upper = lower * (arb(1)/limit).exp()
    assert lower > arb('0.32712936') and upper < arb('0.32712969')
    print("Distinct heights in (1, 10^6]", sum(admissible[2:]))
    print("Leading constant within", lower.str(14), upper.str(14))
    character = dirichlet_char(4,3)
    for rho in acb.zeta_zeros(1,6):
        derivative = abs(acb_series([rho,1],prec=2).zeta()[1])
        beta = abs(rho.dirichlet_l(character))
        assert derivative > arb('0.79') and beta > arb('0.85')
        print(rho.imag.str(12), derivative.str(12), beta.str(12))


if __name__ == "__main__":
    verify()
