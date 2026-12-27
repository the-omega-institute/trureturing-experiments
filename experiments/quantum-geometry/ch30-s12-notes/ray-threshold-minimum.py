"""The least and second least Robin margins on all zero-gate rays of layers 3 to 64,
and the conditional probability of reading the minimizer in the child cell.

Supports ray-threshold-minimum.md. Needs python-flint 0.9.0 and loads
../replay/robin-cover-seeds.py (normal forms) and
../replay/first-frame-qubit-minimum.py (cell geometry). Prints PASS <n> checks.
"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
seeds = run_path(str(HERE.parent / "replay" / "robin-cover-seeds.py"))
geometry = run_path(str(HERE.parent / "replay" / "first-frame-qubit-minimum.py"))
initial_primes, support_forms = seeds["initial_primes"], seeds["support_forms"]
children, effect = geometry["children"], geometry["effect"]

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def primorial(p):
    out = 1
    for q in range(2, p + 1):
        if all(q % r for r in range(2, int(q**0.5) + 1)):
            out *= q
    return out


def sigma_of(exponents, primes):
    out = 1
    for p, e in zip(primes, exponents):
        out *= (p**(e + 1) - 1) // (p - 1)
    return out


def factor_small(n, primes):
    exps = []
    for p in primes:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        exps.append(e)
    assert n == 1
    return exps


def best(limit, excluded=None):
    """Smallest maximizer of sigma(n)/n on 1 <= n <= limit, n != excluded.

    Normal forms (nonincreasing exponents on initial primes) are scanned
    support by support, as in robin-cover-seeds.py.  For n != excluded the
    exchange argument of the note also needs the outward adjacent swaps of
    the excluded integer.
    """
    primes = initial_primes(limit)
    base = base_sigma = totient = 1
    for p in primes:
        base *= p
        base_sigma *= p + 1
        totient *= p - 1
    best_n, best_sigma = 1, 1

    def offer(n, s):
        nonlocal best_n, best_sigma
        if n == excluded or n > limit:
            return
        left, right = s * best_n, best_sigma * n
        if left > right or (left == right and n < best_n):
            best_n, best_sigma = n, s

    while primes:
        if base * best_n <= best_sigma * totient:
            break
        for n, s in support_forms(limit, primes, base, base_sigma):
            offer(n, s)
        p = primes.pop()
        base //= p
        base_sigma //= p + 1
        totient //= p - 1
    if excluded is not None and excluded <= limit:
        plist = initial_primes(2 * excluded)
        exps = factor_small(excluded, plist) + [0]
        plist = plist + [next(q for q in range(plist[-1] + 1, 10**6)
                              if all(q % r for r in range(2, int(q**0.5) + 1)))]
        for i in range(len(plist) - 1):
            if exps[i] != exps[i + 1]:
                swapped = exps[:]
                swapped[i], swapped[i + 1] = swapped[i + 1], swapped[i]
                n = 1
                for p, e in zip(plist, swapped):
                    n *= p**e
                offer(n, sigma_of(swapped, plist))
    return best_n, Fraction(best_sigma, best_n)


def brute_check(limit_max):
    """Compare best(U, excluded) with a divisor sieve for every U <= limit_max."""
    sig = [0] * (limit_max + 1)
    for d in range(1, limit_max + 1):
        for m in range(d, limit_max + 1, d):
            sig[m] += d
    top1 = top2 = None
    ok = True
    for u in range(1, limit_max + 1):
        r = Fraction(sig[u], u)
        if top1 is None or r > top1[1]:
            top1, top2 = (u, r), top1
        elif top2 is None or r > top2[1]:
            top2 = (u, r)
        if u >= 2 and u % 97 == 0:
            m1 = best(u)
            m2 = best(u, excluded=m1[0])
            ok &= m1 == top1 and m2 == top2
    return ok


check(brute_check(30000), "normal-form maximizer and its exclusion agree with a sieve up to 30000")

ctx.prec = 320
C = arb.const_euler().exp()


def ruler(n):
    return C * arb(n).log().log()


def cover(excluded=None):
    segments = []
    for d in range(3, 66):
        X = 64**d
        cap = 2 * X - 1
        while cap >= X:
            z, ratio = best(cap, excluded)
            left = max(X, z)
            lower = ruler(left) - arb(ratio.numerator) / ratio.denominator
            segments.append((d, left, cap, z, lower, z >= X))
            cap = left - 1
    return segments


def odd_max_tail():
    # D(n) < 2 D(odd n) and odd n < 2*64**64 on every ray with t <= 64
    cap = 2 * 64**64 - 1
    primes = initial_primes(2 * cap)[1:]
    base = base_sigma = totient = 1
    for p in primes:
        base *= p
        base_sigma *= p + 1
        totient *= p - 1
    best_n, best_sigma = 1, 1
    while primes:
        if base * best_n <= best_sigma * totient:
            break
        for n, s in support_forms(cap, primes, base, base_sigma):
            if s * best_n > best_sigma * n:
                best_n, best_sigma = n, s
        p = primes.pop()
        base //= p
        base_sigma //= p + 1
        totient //= p - 1
    return Fraction(best_sigma, best_n)


m_star = primorial(251) * primorial(19) * primorial(7) * primorial(5) * primorial(3)**2 * primorial(2)**3
m_two = primorial(257) * primorial(19) * primorial(7) * primorial(3)**3 * primorial(2)**3

first = cover()
lows = [s for s in first if s[5]]
winner = min(lows, key=lambda s: float(s[4].mid()))
check(winner[3] == m_star, "least segment bound is attained at m_*")
check(all(s[4] > winner[4] for s in first if s is not winner), "every other segment bound exceeds R(m_*)")
check(64**63 <= m_star < 2 * 64**63, "m_* lies on layer 63")
v2 = (m_star & -m_star).bit_length() - 1
check(v2 == 9, "v_2(m_*) = 9")
reps = [(63 - k, k) for k in range(2) if m_star % 64**k == 0 and 64**(63 - k) <= m_star // 64**k < 2 * 64**(63 - k)]
check(reps == [(63, 0), (62, 1)] and m_star % 64**2 != 0, "exactly two representations (t,k)")
r_star = winner[4]
check(r_star > arb("0.0901517171047335") and r_star < arb("0.0901517171047336"), "R(m_*) = 0.09015171710473...")

tail = ruler(64**66) - 2 * arb(odd_max_tail().numerator) / odd_max_tail().denominator
check(tail > arb("0.09248"), "all total depths >= 66 have margin > 0.09248")

second = cover(excluded=m_star)
check(len(second) == 197, "the excluded cover has 197 segments")
lows2 = [s for s in second if s[5]]
winner2 = min(lows2, key=lambda s: float(s[4].mid()))
check(winner2[3] == m_two and 64**64 <= m_two < 2 * 64**64, "second least margin at m_2 on layer 64")
others = [s[4] for s in second if s is not winner2]
check(all(x > arb("0.09122") for x in others), "every other excluded segment bound exceeds 0.09122")
r_two = winner2[4]
check(r_two > arb("0.0910539194663") and r_two < arb("0.0910539194664"), "R(m_2) = 0.0910539194663...")
threshold = arb(181) / 2000
check(r_star < threshold and threshold < r_two and tail > threshold, "181/2000 separates m_* from all other integers")

# cells of the parent m_*/64 (depth 62) and of the child m_* (depth 63)
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def cell(address):
    digits = []
    while address > 1:
        address, d = divmod(address, 4)
        digits.append(d)
    v = ROOT
    for d in reversed(digits):
        v = children(v)[d]
    return v


ctx.prec = 1536
w, A = effect(cell(m_star // 64))
o, a = effect(cell(m_star))


def dot(x, y):
    return sum(p * q for p, q in zip(x, y))


neutral = o / w
e = w * w - dot(A, A)
b = o * w - dot(a, A)
c = o * o - dot(a, a)
root = (b * b - e * c).sqrt()
low, high = c / (b + root), (b + root) / e
check(e > 0 and b * b - e * c > 0 and low < neutral < high, "two real generalized eigenvalues around the neutral value")
check(arb("0.174824311655") < neutral < arb("0.174824311657"), "maximally mixed: Pr(Q|P) = 0.17482431...")
check(arb("0.0287387552883") < low < arb("0.0287387552885"), "least conditional probability 0.02873876...")
check(arb("0.218781610102") < high < arb("0.218781610104"), "largest conditional probability 0.21878161...")
octant = arb.pi() / 2  # maximally mixed source, conditioned on the positive octant
check(arb("5.11293424947e-120") < w / octant < arb("5.11293424949e-120"), "parent probability 5.1129e-120")
check(arb("8.93865210708e-121") < o / octant < arb("8.93865210710e-121"), "child probability 8.9387e-121")

print(f"PASS {checks} checks")
