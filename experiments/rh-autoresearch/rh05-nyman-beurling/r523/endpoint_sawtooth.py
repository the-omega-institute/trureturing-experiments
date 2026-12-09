"""One-sided literal Bernoulli increments and rational harmonic extremizers.

Finite arithmetic and scalar-kernel checks only. The full physical source
realization remains an analytic premise; no actual root or Lean acceptance
is certified here.
"""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import hashlib
import json
import random
import sys

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 192
checks = 0


def check(value):
    global checks
    assert value
    checks += 1


def fract(value):
    return value - value.numerator // value.denominator


def bernoulli(value):
    t = fract(value)
    return t*t - t + Q(1, 6)


def harmonic(n):
    return sum((Q(1, j) for j in range(1, n+1)), Q(0))


def ball(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator


# Exact finite identity. Crossings at the right endpoint have zero weight;
# the left endpoint is excluded, even when it is an integer lattice point.
def crossing_weight(x, h, n):
    z = x+h
    first = (n*x).numerator // (n*x).denominator + 1
    last = (n*z).numerator // (n*z).denominator
    return sum((z-Q(k, n) for k in range(first, last+1)), Q(0))


rng = random.Random(523)
fixtures = [(Q(x, 8), Q(h, 32), n)
            for x in range(-8, 9) for h in (1, 4, 8, 16) for n in (1, 2, 7, 16)]
fixtures += [(Q(rng.randint(-500, 500), rng.randint(1, 90)),
              Q(rng.randint(1, 15), rng.randint(1, 90)), rng.randint(1, 64))
             for _ in range(300)]
for x, h, n in fixtures:
    observed = (bernoulli(n*(x+h))-bernoulli(n*x))/(n*n*h)
    expected = (2*fract(n*x)-1)/n+h-2*crossing_weight(x, h, n)/(n*h)
    check(observed == expected)
    check(abs(observed) <= min(Q(1, n), Q(1, 4*n*n*h)))
    check(2*fract(n*(x+h))-1 <= 2*fract(n*x)-1+2*n*h)

# The all-N extremizer includes multiple complete periods and partial blocks.
rational_fixtures = 0
strict_improvement = False
for q in range(1, 66):
    harmonics = [Q(0)]
    for k in range(1, 5*q+1):
        harmonics.append(harmonics[-1]+Q(1, k))
    mid = q//2
    cap = harmonics[mid]-Q(2*mid, q) if q > 1 else Q(-1)
    ps = range(1, q) if q > 1 else (0,)
    for p in ps:
        if gcd(p, q) != 1:
            continue
        actual = extremal = partial = tail_partial = Q(0)
        for n in range(1, 5*q+1):
            value = 2*fract(Q(n*p, q))-1
            actual += value/n
            extremal += (2*fract(Q(n*(q-1), q))-1)/n
            partial += value
            if n > q:
                tail_partial += value
                check(tail_partial <= Q(q, 4))
            check(actual <= extremal)
            check(actual <= cap)
            if q > 1:
                check(actual <= cap-harmonics[n//q]/q)
            check(partial <= Q(q, 4))
            check(ball(actual) < arb(q).log() if q > 1 else actual < 0)
            if n <= q:
                check(actual <= harmonics[n]-Q(2*n, q))
            if n == q:
                check(actual <= harmonics[q]-2)
            if q > 1 and p == q-1 and n == mid:
                check(actual == cap)
            if q > 1:
                old = (1+Q(1, q))*harmonics[min(n, q-1)]-harmonics[n]/q
                if old > 0 and ball(old) > arb(q).log():
                    strict_improvement = True
        rational_fixtures += 1
check(strict_improvement)

# The complete tail estimate uses |B2(u)-B2(v)|<=1/4, and is not
# represented by a finite tail with the remaining infinite mass deleted.
for den in (32, 33, 64, 100, 511, 1024):
    for num in (1, 2, 3):
        h = Q(num, den)
        if h > Q(1, 32):
            continue
        n = (h.denominator+2*h.numerator-1)//(2*h.numerator)
        check(n == (den+2*num-1)//(2*num))
        t = n*h
        check(Q(1, 2) <= t < Q(17, 32))
        check(t+1/(4*t) <= Q(545, 544))
        check(Q(13)+Q(3, 63)+Q(545, 544) < 15)

# Independent symbolic recovery of the original physical smoothing budget.
y, t, al, be = sp.symbols('y t alpha beta', positive=True)
Ly = (y+al)*(y+be)
ell = sp.diff(Ly, y)/Ly
R3 = (2*t+al+be)/(2*((t+al)*(t+be))**2)
R4 = ((t+al)**2+(t+al)*(t+be)+(t+be)**2)/(3*((t+al)*(t+be))**3)
W = 2*Ly*(3*(y-t)*R4+2*R3)
check(sp.cancel(sp.diff(W, y)-ell*W-6*Ly*R4) == 0)
check(sp.cancel(W.subs(t, y)-2*ell) == 0)
check(sp.cancel(sp.diff(R3, t)+3*R4) == 0)
check(sp.cancel(2*Ly*R3.subs(t, y)-ell) == 0)
check(Q(110, 27)*Q(1, 36)*2 == Q(55, 243))
check(Q(55, 243)*10 < 3)  # pi^2<10

# Orientation cannot be reversed: near an integer from the left the same
# harmonic sums grow positively, while at the integer they are negative.
for n in (2, 8, 32, 128):
    eps = Q(1, n*n)
    lhs = sum(((2*fract(-j*eps)-1)/j for j in range(1, n+1)), Q(0))
    check(lhs == harmonic(n)-2*n*eps)
    check(lhs > 0)

result = {
    'input_commit': '9bd37a34f898e021e876d073b08fccc0a93b4465',
    'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'python': sys.version.split()[0],
    'supporting_assertions': checks,
    'finite_increment_fixtures': len(fixtures),
    'reduced_rational_fixtures': rational_fixtures,
    'all_N_claim': 'H_N(p/q)<=Cq-Harmonic(floor(N/q))/q, Cq=Harmonic(floor(q/2))-2floor(q/2)/q, q>=2',
    'sharp_cap_attained': 'p=q-1, N=floor(q/2)',
    'conditional_root_consequence': 'lower rational endpoint denominator q>2exp(Y-15)',
    'analytic_source_verified': False,
    'actual_root_pair_acquired': False,
    'lean_verified': False,
}
out = Path(__file__).with_suffix('.json')
out.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result))
