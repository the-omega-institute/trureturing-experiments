"""Verify the margin against factoring charge increments into literal guards."""

from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

import sympy as sp


proof = run_path(str(Path(__file__).with_name('native-quotient-two-parameter-optimum-replay.py')))
overlap = proof['overlap']
reduce_radical = proof['reduce_radical']
interval = proof['interval']
trigrams = list(product((-1, 1), repeat=3))
primes = (2, 3, 5, 7, 11, 13)
admitted = []
excluded = 0
for left, right in product(trigrams, repeat=2):
    if sum(a != b for a, b in zip(left, right)) != 1:
        continue
    real, imaginary = overlap((1, *left), (1, *right))
    modulus_squared = reduce_radical(real**2 + imaginary**2)
    if reduce_radical(real - sp.Rational(1, 2)) == reduce_radical(imaginary) == 0:
        admitted.append(prod(p for p, s in zip(primes, left + right) if s == 1))
    else:
        assert interval(modulus_squared)[1] < sp.Rational(6, 25)
        excluded += 1
assert sorted(admitted) == [2, 130, 165, 182, 231, 15015]
assert excluded == 18
print('PASS. Only the six real half-overlaps can reach the joint guard even with an ancillary factor.')
