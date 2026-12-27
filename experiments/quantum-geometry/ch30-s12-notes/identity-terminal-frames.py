"""Checks for identity-terminal-frames.md (python-flint 0.9.0). Prints PASS <n> checks.

Gates 1 and 63 repeated t = 3s times both end at the identity operator; their
parents are A_t = (64^(t+1)-1)/63 and B_t = 2^(6t+1)-1.  The program checks the
order densities, the two worked depths, the constructions, and the numbers in
the depth averages.
"""
from fractions import Fraction
from math import gcd
from flint import arb, ctx

ctx.prec = 160
checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(200000)
PRSET = set(PR)


def prime_factors(n):
    out = []
    for q in PR:
        if q * q > n:
            break
        if n % q == 0:
            out.append(q)
            while n % q == 0:
                n //= q
    if n > 1:
        out.append(n)
    return out


def order(g, m, phi):
    o = phi
    for q in prime_factors(phi):
        while o % q == 0 and pow(g, o // q, m) == 1:
            o //= q
    return o


ORD = {p: order(2, p, p - 1) for p in PR if p > 2}


def lcm(a, b):
    return a * b // gcd(a, b)


def ord_pj(p, j):
    o = ORD[p]
    w, x = 0, pow(2, o, p ** (j + 2)) - 1
    while x % p == 0 and w <= j:
        x //= p
        w += 1
    return o * p ** max(0, j - w)


def ord63(p, j):
    """ord_{63 p^j}(2)."""
    if p == 3:
        return lcm(ord_pj(3, j + 2), 3)
    if p == 7:
        return lcm(6, ord_pj(7, j + 1))
    return lcm(6, ord_pj(p, j))


C = arb.const_euler().exp()
H = arb(64).log()


def ar(fr):
    return arb(fr.numerator) / arb(fr.denominator)


# ---------- Part 1: order densities (Moree, Theorem 2, base g = 2: g0 = 2, h = 1, D(g0) = 8) ----------
def delta2(d):
    eps1 = Fraction(1)
    if d % 2 == 0 and 8 % 2 == 0 and (4 * d) % 8 == 0:
        nu = 0
        x = Fraction(8, d)
        num, den = x.numerator, x.denominator
        while num % 2 == 0:
            num //= 2
            nu += 1
        while den % 2 == 0:
            den //= 2
            nu -= 1
        gamma = max(0, nu)
        eps1 = 1 + Fraction(-1, 2) ** (2 ** gamma)
    prod = Fraction(1)
    for q in prime_factors(d):
        prod *= Fraction(q * q, q * q - 1)
    return eps1 / d * prod


dens = {d: delta2(d) for d in (2, 3, 6, 9)}
check(dens == {2: Fraction(17, 24), 3: Fraction(3, 8), 6: Fraction(17, 64), 9: Fraction(1, 8)}, "densities 17/24, 3/8, 17/64, 1/8")
dA = 1 - dens[9]
dB = 1 - dens[2] - dens[3] + dens[6]
check(dA == Fraction(7, 8) and dB == Fraction(35, 192), "delta_A = 7/8 and delta_B = 35/192")
odd = [p for p in PR if p > 7]
fA = sum(1 for p in odd if ORD[p] % 9) / len(odd)
fB = sum(1 for p in odd if gcd(ORD[p], 6) == 1) / len(odd)
check(abs(fA - 7 / 8) < 0.01 and abs(fB - 35 / 192) < 0.01, "empirical frequencies below 2 10^5 within 0.01 of 7/8 and 35/192")

# ---------- Part 2: order constraints on the prime factors ----------
ok = True
for t in range(3, 151, 3):
    for p in PR[1:1229]:
        if pow(64, t + 1, 63 * p) % (63 * p) == 1 % (63 * p) and p not in (3, 7):
            ok &= ORD[p] % 9 != 0
        if pow(2, 6 * t + 1, p) == 1:
            ok &= gcd(ORD[p], 6) == 1
check(ok, "odd p < 10^4 dividing A_t have 9 not dividing ord_p 2; dividing B_t have ord_p 2 prime to 6 (3 | t <= 150)")


# ---------- Part 3: the two worked depths ----------
def d_bounds(n, bound=10000):
    """Interval for D(n) = sigma(n)/n: exact over primes < bound, a bound for the cofactor."""
    lo = Fraction(1)
    m = n
    for p in PR:
        if p >= bound:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            lo *= Fraction(p ** (e + 1) - 1, (p - 1) * p ** e)
    count = (m.bit_length() * 1000) // 13287 + 1 if m > 1 else 0  # log_2(10^4) > 13.287
    hi = ar(lo) * (arb(1) + arb(1) / (bound - 1)) ** count
    return ar(lo), hi


def first_low(n, dlo, dhi):
    """First lowest frame on the ray 64^k n for every D(n) in [dlo, dhi], or None if not determined."""
    u = arb(n).log() / H
    wlo = 63 * dlo / (64 * C)
    whi = 63 * dhi / (64 * C)
    for k in range(0, 12):
        val = arb(64) ** k * (1 + 1 / (u + k)).log()
        if val < wlo:
            continue
        if val >= whi:
            return k
        return None
    return None


A69, B69 = (64 ** 70 - 1) // 63, 2 ** 415 - 1
a_lo, a_hi = d_bounds(A69)
b_lo, b_hi = d_bounds(B69)
check(first_low(A69, a_lo, a_hi) == 2 and first_low(B69, b_lo, b_hi) == 1, "t = 69: first lowest frames 2 (gate 1) and 1 (gate 63)")

check(7237 in PRSET, "7237 is prime")
A7236, B7236 = (64 ** 7237 - 1) // 63, 2 ** 43417 - 1
# Prime factors of A_7236 are 1 mod 7237 and at most log_2(A)/log_2(7238) in number.
K = A7236.bit_length() * 1000 // 12821 + 1  # log_2 7238 > 12.821
ub = arb(0)
for k in range(1, K + 1):
    ub += arb(1) / (7237 * k)
ok = all(A7236 % p for p in PR[:2000] if p % 7237 != 1)
check(ok and ub.exp() < arb("1.001616"), "D(A_7236) < exp(sum 1/(7237 k)) < 1.001616")
b2_lo, b2_hi = d_bounds(B7236)
check(b2_lo > arb("1.05520") and b2_hi < arb("1.47367"), "1.05520 < D(B_7236) < 1.47367")
check(first_low(A7236, arb(1), ub.exp()) == 2 and first_low(B7236, b2_lo, b2_hi) == 3, "t = 7236: first lowest frames 2 (gate 1) and 3 (gate 63)")

# ---------- Part 4: the two constructions for y = 40 ----------
y = 40


def is_prime(n):
    if n < 2:
        return False
    for b in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if n % b == 0:
            return n == b
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for b in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        x = pow(b, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


SA = [p for p in PR if 2 < p <= y and 126 % p and ORD[p] % 9]
M = 1
for p in SA:
    M = lcm(M, order(64, p, p - 1))
mod = lcm(6 * M, 18)
r = next(x for x in range(mod) if x % (6 * M) == 6 * M - 1 and x % 18 == 11)
ell = next(x for x in range(r, r + 10 ** 6 * mod, mod) if is_prime(x))
t = (5 * ell - 1) // 6
ok = M % 3 != 0 and t % 3 == 0 and (t + 1) % M == 0
ok &= all(pow(64, t + 1, 63 * p) == 1 for p in SA)
ok &= ell > 31 and ell % 31 != 0 and 6 * t + 1 == 5 * ell
check(ok, "positive end: 3 does not divide M, 3 | t, M | t+1, every chosen prime divides A_t, B_t = 2^(5 l) - 1")

SB = [p for p in PR if 2 < p <= y and gcd(ORD[p], 6) == 1]
M2 = 1
for p in SB:
    M2 = lcm(M2, ORD[p])
inv6 = pow(6, -1, M2)
mod2 = 3 * M2
r2 = next(x for x in range(mod2) if x % M2 == inv6 and x % 3 == 2)
ell2 = next(x for x in range(r2, r2 + 10 ** 6 * mod2, mod2) if is_prime(x))
t2 = 5 * ell2 - 1
ok = gcd(M2, 6) == 1 and t2 % 3 == 0 and (6 * t2 + 1) % M2 == 0
ok &= all(pow(2, 6 * t2 + 1, p) == 1 for p in SB)
ok &= (64 ** 5 - 1) % ell2 != 0
check(ok, "negative end: M prime to 6, 3 | t, M | 6t+1, every chosen prime divides B_t")

# ---------- Part 5: depth averages ----------
# 5a. E Y over p <= 5000, j <= 6: all terms nonnegative, sum in (0.05014712792730, 0.05014712792732).
ey = arb(0)
nonneg = True
for p in PR[1:]:
    if p > 5000:
        break
    for j in range(1, 7):
        o = ord_pj(p, j) if p not in (3, 7) else None
        a = ord63(p, j)
        g = gcd(18, a)
        u = Fraction(g, a) if 6 % g == 0 else Fraction(0)
        v = Fraction(1, o) if (o is not None and gcd(o, 18) == 1) else Fraction(0)
        nonneg &= u >= v
        fac = (arb(p) ** (j + 1) - 1) / (arb(p) * (arb(p) ** j - 1))
        ey += fac.log() * ar(u - v)
ey = ey / H
check(nonneg, "every term u - v is nonnegative for p <= 5000, j <= 6")
check(ey > arb("0.05014712792730") and ey < arb("0.05014712792732"), "partial sum of E Y in (0.05014712792730, 0.05014712792732)")
check(H / 63 * arb("0.05014712") > arb("0.00331"), "(ln 64/63) 0.05014712 > 0.00331")

# 5b. Small primes below N = 65536 and the tail.
N = 65536
sA = arb(0)
sB = arb(0)
for p in PR[1:]:
    if p >= N:
        break
    o = ORD[p]
    a = 18 if p == 3 else (42 if p == 7 else lcm(6, o))
    g = gcd(18, a)
    if 6 % g == 0:
        sA += arb(g) / (a * (p - 1))
    if gcd(o, 18) == 1 and p not in (3, 7):
        sB += arb(1) / (o * (p - 1))
tail = arb(N) / (N - 1) * (1 + arb(2).log() / arb(N).log()) / (arb(N).sqrt() * (1 - 1 / arb(2).sqrt()))
check(sA < arb("0.267545") and sB < arb("0.015274") and tail < arb("0.014171"), "small-prime sums < 0.267545, 0.015274 and tail < 0.014171")
check(arb("0.015274") + arb("0.014171") < arb("0.02945"), "E ln D_B < 0.02945")
check((arb("0.267545") + 6 * arb("0.014171")) / H < arb("0.085"), "E Y <= E ln D_A / ln 64 < 0.085")

# 5c. The threshold window and the oscillation.
check(all(((64 ** (3 * s + 1) - 1) // 63) % 65 == 0 for s in range(1, 400, 2)), "65 | A_{3s} for odd s")
check(Fraction(6, 5) * Fraction(14, 13) == Fraction(84, 65) and Fraction(84, 65) > Fraction(129, 100), "D(65) = 84/65 > 1.29")
check(arb(1) / 2 - arb("0.02945") / arb("1.17").log() > arb("0.312"), "1/2 - 0.02945/ln 1.17 > 0.312")
check((arb("0.312") - arb("0.085")) * (1 - arb(117) / 129) > arb("0.0211"), "(0.312 - 0.085)(1 - 117/129) > 0.0211")

# 5d. The shift: prime powers p^j (p < 200, j <= 2) dividing B_{3s} divide A_{3(s+c)}.
pps = [(p, j) for p in PR[1:46] for j in (1, 2) if p not in (3, 7)]
Lo = 1
for p, j in pps:
    o = ord_pj(p, j)
    if gcd(o, 18) == 1:
        Lo = lcm(Lo, o)
c = (-5 * pow(18, -1, Lo)) % Lo
ok = True
for s in range(0, 3000):
    for p, j in pps:
        q = p ** j
        if pow(2, 18 * s + 1, q) == 1:
            ok &= pow(64, 3 * (s + c) + 1, 63 * q) == 1
check(ok, "the shift s -> s + c maps prime powers of B_{3s} into those of A_{3(s+c)} (p < 200, j <= 2, s < 3000)")
print(f"PASS {checks} checks")
