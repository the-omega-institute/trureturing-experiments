"""Certify that each single-prime denominator occurs in the first nine positive zero addresses."""

from math import prod
from flint import acb, arb, ctx

ctx.prec = 128
primes = (2, 3, 5, 7, 11, 13)
logs = tuple(arb(p).log() for p in primes)
singletons = {}
min_margin = arb(1)
for index, zero in enumerate(acb.zeta_zeros(1, 9), 1):
    signs = [(zero.imag * logp).cos() for logp in logs]
    assert all(value > 0 or value < 0 for value in signs)
    denominator = prod(p for p, value in zip(primes, signs) if value > 0)
    if denominator in primes:
        singletons.setdefault(denominator, index)
    for value in signs:
        min_margin = min_margin.min(abs(value))
assert tuple(singletons[p] for p in primes) == (6, 7, 4, 9, 2, 1)
assert min_margin > arb("0.0258")
print(singletons, min_margin.lower())
