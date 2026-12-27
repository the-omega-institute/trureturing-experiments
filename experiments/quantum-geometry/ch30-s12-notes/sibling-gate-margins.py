"""Checks for sibling-gate-margins.md. Standard library only. Prints PASS <n> checks.

Four sibling cells q_s = 64 b + s, s in S = {1, 8, 57, 26}, under one parent b:
the local constants K_p, the product bound prod_s H_s <= K N/phi(N), and the
Chinese-remainder construction that attains the forced product with balance.
"""
from fractions import Fraction
from math import gcd, prod
import random

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(20000)


def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def Dpp(p, e):
    return Fraction(p ** (e + 1) - 1, (p - 1) * p ** e)


def factor(n):
    f = {}
    for p in PR:
        if p * p > n:
            break
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def odd(n):
    while n % 2 == 0:
        n //= 2
    return n


S = [1, 8, 57, 26]


def Kp(p, S):
    return max(prod((Dpp(p, vp(abs(s - a), p)) for s in S if s != a), start=Fraction(1)) for a in S)


shared = sorted({p for a in S for s in S if s != a for p in factor(abs(s - a)) if p % 2})
check(shared == [3, 5, 7, 31], "odd primes dividing a gate difference: 3, 5, 7, 31")
Ks = {p: Kp(p, S) for p in shared}
check(Ks == {3: Fraction(13, 9), 5: Fraction(31, 25), 7: Fraction(456, 343), 31: Fraction(32, 31)}, "K_3, K_5, K_7, K_31 = 13/9, 31/25, 456/343, 32/31")
K = 2 ** (len(S) - 1) * prod(Ks.values(), start=Fraction(1))
check(K == Fraction(505856, 25725), "K = 8 prod K_p = 505856/25725")

# The product bound prod_s H_s <= K N/phi(N), N = 2 lcm(odd q_s), on random parents and on parents
# with high valuations at the shared primes.
rng = random.Random(796)
ok = True
parents = [rng.randrange(1, 10 ** 6) for _ in range(400)]
for p in shared:
    for e in (2, 3):
        for a in S:
            # 64 b + a = 0 mod p^e
            b0 = (-a * pow(64, -1, p ** e)) % p ** e
            parents += [b0 + p ** e * rng.randrange(0, 500) for _ in range(5)]
for b in parents:
    qs = [64 * b + s for s in S]
    H = [2 * prod((Dpp(p, e) for p, e in factor(odd(q)).items()), start=Fraction(1)) for q in qs]
    L = 1
    for q in qs:
        oq = odd(q)
        L = L * oq // gcd(L, oq)
    N = 2 * L
    ratio = Fraction(1)
    for p in factor(N):
        ratio *= Fraction(p, p - 1)
    ok &= prod(H, start=Fraction(1)) <= K * ratio
check(ok, "prod_s H_s <= K N/phi(N) on 480 parents, including high valuations at 3, 5, 7, 31")

# For every odd p, the gate with the largest valuation leaves the others at v_p(q_s) <= v_p(s - a).
ok = True
for b in parents[:200]:
    qs = {s: 64 * b + s for s in S}
    for p in (3, 5, 7, 11, 13, 31):
        a = max(S, key=lambda s: vp(qs[s], p))
        ok &= all(vp(qs[s], p) <= vp(abs(s - a), p) for s in S if s != a)
check(ok, "the gate of largest valuation leaves v_p(q_s) <= v_p(s - a) for the others")

# Construction: every odd p <= z gets its largest power p^e <= z; shared primes go to the gate attaining K_p
# (with e larger than every v_p(s - a)), the others greedily to the gate with the least forced product.
z = 1000
odd_pr = [p for p in PR if 2 < p <= z]
pe = {}
for p in odd_pr:
    e = 1
    while p ** (e + 1) <= z:
        e += 1
    pe[p] = e
assign = {}
forced = {s: Fraction(1) for s in S}
for p in shared:
    a = max(S, key=lambda a: prod((Dpp(p, vp(abs(s - a), p)) for s in S if s != a), start=Fraction(1)))
    assign[p] = a
    forced[a] *= Dpp(p, pe[p])
    for s in S:
        if s != a:
            forced[s] *= Dpp(p, vp(abs(s - a), p))
check(all(pe[p] > max(vp(abs(s - assign[p]), p) for s in S if s != assign[p]) for p in shared), "assigned powers exceed the valuations of the gate differences")
for p in odd_pr:
    if p in assign:
        continue
    a = min(S, key=lambda s: forced[s])
    assign[p] = a
    forced[a] *= Dpp(p, pe[p])
mod = 1
b = 0
for p in odd_pr:
    m = p ** (pe[p] + 1)
    r = ((p ** pe[p] - assign[p]) * pow(64, -1, m)) % m  # 64 b + a = p^e mod p^(e+1): valuation exactly e
    # combine b mod `mod` with r mod m
    t = ((r - b) * pow(mod, -1, m)) % m
    b += mod * t
    mod *= m
qs = {s: 64 * b + s for s in S}
local = {s: prod((Dpp(p, vp(qs[s], p)) for p in odd_pr), start=Fraction(1)) for s in S}
check(local == forced, "the CRT parent has exactly the forced local factors at every odd p <= 1000")
Lz = prod((Dpp(p, pe[p]) for p in odd_pr), start=Fraction(1))
check(prod(local.values(), start=Fraction(1)) == Lz * prod(Ks.values(), start=Fraction(1)), "forced product = D(odd lcm(1..1000)) prod K_p")
check(max(local.values()) / min(local.values()) < Fraction(11, 10), "greedy balance: the four forced factors are within 10%")
print(f"PASS {checks} checks")
