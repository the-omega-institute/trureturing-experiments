"""Finite ingredients of finite-height-pair-weights.md.

Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/finite-height-pair-weights.py
"""

import random
from fractions import Fraction as F
from itertools import product
from math import comb, cos, factorial, isqrt, log, pi, sin, sqrt

from notes_common import SIGNS, UNITS, check, close, finish, mm, rotation

SIGMA = F(1, 32)
check("both tests have the Fourier support [-1/32, 1/32]", F(6, 2*96) == SIGMA == F(12, 2*192))


# --- the two tests --------------------------------------------------------------------------------------------------------------
def spline(n):
    """Pieces of the density of a sum of n uniform variables on [-1/2, 1/2]: B_n(x) on [j - n/2, j + 1 - n/2]."""
    def value(x, der=0):
        total = F(0)
        for k in range(n + 1):
            y = x + F(n, 2) - k
            if y > 0:
                total += (-1)**k*comb(n, k)*F(factorial(n - 1), factorial(n - 1 - der))*y**(n - 1 - der)
        return total/factorial(n - 1)
    return value


def sinc(x):
    return 1.0 if x == 0 else sin(x)/x


def simpson(f, a, b, n):
    h = (b - a)/n
    return h/3*(f(a) + f(b) + sum((4 if i % 2 else 2)*f(a + i*h) for i in range(1, n)))


TESTS = {}
for n, c in ((6, 96), (12, 192)):
    B = spline(n)
    m0, m2 = c*B(F(0)), -c**3*B(F(0), 2)/(4*pi**2)
    TESTS[n] = (c, B, float(m0), float(m2))
check("B_6(0) = 11/20, so the integral of sinc^6(pi u/96) is 96 * 11/20", spline(6)(F(0)) == F(11, 20))
for n, (c, B, m0, m2) in TESTS.items():
    num0 = 2*simpson(lambda u: sinc(pi*u/c)**n, 0, 40*c, 200000)
    num2 = 2*simpson(lambda u: u*u*sinc(pi*u/c)**n, 0, 400*c, 400000)
    check("n = %d: the moments %.6f and %.4f agree with numerical integration" % (n, m0, m2),
          abs(num0 - m0) < 1e-6*m0 and abs(num2 - m2) < 2e-3*m2)
c, B, m0, m2 = TESTS[6]
print("     R_*: the integral is positive exactly for A > %.6f" % sqrt(m2/m0))
check("R_*: A^2 > m2/m0 makes the integral positive, A = 50 works", m0 - m2/50**2 > 0 > m0 - m2/(0.99*sqrt(m2/m0))**2)
c, B, m0, m2 = TESTS[12]
A = sqrt(3*m2/m0)
norm1 = 2*simpson(lambda u: abs(1 - u*u/A**2)*sinc(pi*u/c)**12, 0, 40*c, 400000)
check("R_12 with A = sqrt(3 m2/m0) = %.4f: the L1 norm is at most twice the integral" % A, norm1 <= 2*(m0 - m2/A**2))


def rhat(alpha):
    """Fourier transform of (1 - u^2/A^2) sinc^12(pi u/192) at a rational alpha."""
    x = F(c)*alpha
    return float(c*B(x)) + float(c**3*B(x, 2))/(4*pi**2*A**2)


grid = [SIGMA*k/400 for k in range(401)]
table = [rhat(a) for a in grid]
check("R_12: the transform at 0 is the integral m0 - m2/A^2", abs(table[0] - (m0 - m2/A**2)) < 1e-9*m0)
low = min(table[0] + 2*simpson(lambda t: t*table[round(t/float(SIGMA)*400)]*cos(x*t), 0, float(SIGMA), 400)
          for x in range(0, 2001, 5))
check("R_12: Z = R^(0) + int |a| R^(a) cos(sLa) da >= (1 - 2 sigma^2) R^(0) on 0 <= sL <= 2000", low >= (1 - 2/1024)*table[0])


# --- arcs, Haar masses and restoration ------------------------------------------------------------------------------------------
def meet(i, j):
    """Length of the intersection of two arcs [a, a + 1) and [b, b + 1) on the circle R/2Z (unit = pi)."""
    total = F(0)
    for shift in (-2, 0, 2):
        lo, hi = max(i, j + shift), min(i + 1, j + shift + 1)
        total += max(F(0), hi - lo)
    return total


ok = True
for k in range(-12, 13):
    delta = F(k, 12)
    for s, t in product((F(-1, 2), F(1, 2)), repeat=2):
        ok = ok and meet(s, t - delta) == (1 - abs(delta) if s == t else abs(delta))
check("a half circle meets a shifted half circle in length pi - |delta| or |delta|", ok)
flip = {p: F(k, 7) for p, k in zip((7, 11, 13), (1, 2, 3))}
odd = sum((flip[7] if a else 1 - flip[7])*(flip[11] if b else 1 - flip[11])*(flip[13] if e else 1 - flip[13])
          for a, b, e in product((0, 1), repeat=3) if (a + b + e) % 2)
check("an odd number of independent flips has the weight (1 - prod(1 - 2 f_p))/2", odd == (1 - (1 - 2*flip[7])*(1 - 2*flip[11])*(1 - 2*flip[13]))/2)


def cycle(s):
    r = rotation(UNITS[s])
    return tuple(next(j for j in range(3) if r[j][i] != 0) for i in range(3))


ok = all(cycle(s) != (0, 1, 2) and len(set(cycle(s))) == 3 for s in SIGNS)
ok = ok and len({(cycle(s), s[0]*s[1]*s[2]) for s in SIGNS}) == 2
ok = ok and all((tuple(cycle(t)[cycle(s)[i]] for i in range(3)) == (0, 1, 2)) == (s[0]*s[1]*s[2] != t[0]*t[1]*t[2])
                for s in SIGNS for t in SIGNS)
check("right rotors cycle the axes by the sign product, and two cycles cancel iff the products differ", ok)

# --- resonances ----------------------------------------------------------------------------------------------------------------
LIMIT = 6000
sieve = bytearray([1])*(LIMIT + 1)
BASE = {}
for p in range(2, LIMIT + 1):
    if sieve[p]:
        sieve[p*p::p] = bytearray(len(sieve[p*p::p]))
        q = p
        while q <= LIMIT**2:
            BASE[q] = p
            q *= p
SMALL = sorted(x for x in BASE if x <= LIMIT)


def lam(n):
    return log(BASE[n]) if n in BASE else 0.0


def resonant(num, den):
    """'one' if num = den, n if num/den is n or 1/n for a prime power n, else None."""
    if num == den:
        return "one"
    n, r = divmod(max(num, den), min(num, den))
    return n if r == 0 and n in BASE else None


def predicted(a, c):
    """The resonances of section 1 with k <= LIMIT: (sum, k, value)."""
    out = set()
    for k in SMALL:
        if c == 1 and k == a:
            out.add(("q/k", k, "one"))
        if a == 1 and k == c:
            out.add(("qk", k, "one"))
        if c == 1 and a % k == 0 and a//k in BASE:
            out.add(("q/k", k, a//k))
        if a == 1 and c % k == 0 and c//k in BASE:
            out.add(("qk", k, c//k))
        if c == 1 and k % a == 0 and k//a in BASE and BASE.get(a) == BASE[k]:
            out.add(("q/k", k, k//a))
        if a == 1 and BASE.get(c) == BASE[k]:
            out.add(("q/k", k, c*k))
        if a == 1 and k % c == 0 and k//c in BASE and BASE.get(c) == BASE[k]:
            out.add(("qk", k, k//c))
        if c == 1 and BASE.get(a) == BASE[k]:
            out.add(("qk", k, a*k))
        if a > 1 and c > 1 and k == a and c in BASE:
            out.add(("q/k", k, c))
        if a > 1 and c > 1 and k == c and a in BASE:
            out.add(("qk", k, a))
    return out


def gcd(x, y):
    while y:
        x, y = y, x % y
    return x


ok, worst = True, 0.0
for a in range(1, 31):
    for c in range(1, 31):
        if gcd(a, c) != 1 or a == c:
            continue
        found, one, two = set(), 0.0, 0.0
        for k in SMALL:
            for which, num, den in (("q/k", a, c*k), ("qk", a*k, c)):
                r = resonant(num, den)
                if r is not None:
                    found.add((which, k, r))
                    if r == "one":
                        one += lam(k)/sqrt(k)
                    else:
                        two += lam(k)*lam(r)/sqrt(k*r)
        ok = ok and found == predicted(a, c) and one <= log(a*c)/sqrt(a*c) + 1e-12
        worst = max(worst, two*sqrt(a*c)/log(2*a*c)**2)
check("for all reduced a/c != 1 with a, c <= 30 the resonances k <= %d are exactly the listed cases" % LIMIT, ok)
check("their weights stay below 2 log^2(2ac)/sqrt(ac) (largest ratio %.3f)" % worst, worst < 2)


def mode_sum(primes):
    """Sum over m in Z^r of prod p^(-|m_p|/2) log^2(2 prod p^|m_p|), in closed form."""
    s = []
    for p in primes:
        w = 1/sqrt(p)
        s.append(((1 + w)/(1 - w), 2*log(p)*w/(1 - w)**2, 2*log(p)**2*w*(1 + w)/(1 - w)**3))
    base = 1.0
    for s0, _, _ in s:
        base *= s0
    r1 = [s1/s0 for s0, s1, _ in s]
    return base*(log(2)**2 + 2*log(2)*sum(r1) + sum(s2/s0 for s0, _, s2 in s)
                 + sum(r1[i]*r1[j] for i in range(len(s)) for j in range(len(s)) if i != j))


direct = sum(log(2*2**abs(x)*3**abs(y)*5**abs(z))**2/sqrt(2**abs(x)*3**abs(y)*5**abs(z))
             for x in range(-80, 81) for y in range(-50, 51) for z in range(-35, 36))
C0 = mode_sum((2, 3, 5, 7, 11, 13))
check("the closed form of the mode sum agrees with a direct sum over three primes", abs(direct/mode_sum((2, 3, 5)) - 1) < 1e-9)
print("     the mode sum over Z^6 is C0 = %.1f" % C0)

# --- minorant of a box -----------------------------------------------------------------------------------------------------------
rng = random.Random(1)
ok = True
for _ in range(20000):
    ind = [rng.randint(0, 1) for _ in range(6)]
    up = [x + rng.random()*2 for x in ind]
    lo = [x - rng.random()*2 for x in ind]
    prod_up = 1.0
    for x in up:
        prod_up *= x
    minor = prod_up - sum((up[p] - lo[p])*prod_up/up[p] for p in range(6))
    ok = ok and minor <= min(ind) + 1e-9
check("the product minorant stays below the indicator of the box (20000 random cases)", ok)
print("     degree M = L/%.1f keeps every mode a/c with a, c <= T^(1/128)" % (128*log(30030)))
finish()
