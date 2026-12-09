"""Verify matched native clocks and the signed imaginary discriminator."""

from math import prod
from pathlib import Path
from runpy import run_path

import sympy as sp


proof = run_path(str(Path(__file__).with_name('native-quotient-two-parameter-optimum-replay.py')))
one = (2, 0, 0, 0)
zero = sp.zeros(2)
axes = proof['pauli']
rho = proof['matrix'] / 4
reduce_radical = proof['reduce_radical']
primes = (2, 3, 5, 7, 11, 13)
spin_flip = sp.kronecker_product(axes[1], axes[1])
opposite = spin_flip * rho.conjugate() * spin_flip


def spin(unit):
    return (unit[0] * sp.eye(2) - sp.I * sum(
        (coefficient * axis for coefficient, axis in zip(unit[1:], axes)), zero
    )) / 2


def gate(address):
    trigrams = tuple(1 if address % p == 0 else -1 for p in primes)
    assert prod(p for p in primes if address % p == 0) == address
    left, right = (1, *trigrams[:3]), (1, *trigrams[3:])
    return sp.kronecker_product(spin(left), spin(right).conjugate())


def word(addresses):
    return [gate(address) for address in addresses]


registered = sp.Matrix([1, 0, 0, 1]) / sp.sqrt(2)


def check(steps, state):
    prefix = sp.eye(4)
    for step in steps:
        current_lift = prefix * registered
        assert sp.expand((current_lift.H * step * current_lift)[0]) == sp.Rational(1, 2)
        assert reduce_radical((state * prefix.H * step * prefix).trace()) == sp.Rational(1, 2)
        prefix = (step * prefix).applyfunc(sp.expand)
    return prefix


stationary = word((231, 231, 231))
rotation = word((231, 715, 2))
stationary_reverse = [step.H for step in reversed(stationary)]
rotation_reverse = [step.H for step in reversed(rotation)]
expected = sp.kronecker_product(axes[2], axes[2])
for state in (rho, opposite):
    assert check(stationary, state) == sp.eye(4)
    assert check(rotation, state) == expected
    assert check(rotation + stationary_reverse, state) == expected
    assert check(stationary + rotation_reverse, state) == expected
    assert expected * registered == registered and expected**2 == sp.eye(4)
    probe = check(word((231, 231, 7, 30, 429)), state)
    assert probe == sp.I * sp.kronecker_product(sp.eye(2), axes[1])
    assert probe**2 == -sp.eye(4)

local = 2 * proof['score'] * proof['radical'] / 3
assert reduce_radical((rho * probe).trace()) == -3 * sp.I * local
assert reduce_radical((opposite * probe).trace()) == 3 * sp.I * local
print('PASS. Both optimal preparations have matched three-step programs with guarded adjoints.')
print('The quadratic Landau moment equals +1 for both; the signed five-step probe separates them.')
