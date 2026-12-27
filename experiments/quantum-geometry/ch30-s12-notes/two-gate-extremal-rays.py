"""Checks for two-gate-extremal-rays.md. Standard library only. Prints PASS <n> checks.

The block code behind the near-linear covering bound for the gates 4 and 8,
the covering bound itself on small moduli, and the arithmetic of the
divisor-ratio construction and of the moment bound.
"""
from fractions import Fraction
from math import cos, exp, gcd, log, pi, prod

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def centered(num, q):
    """Centered residue of num/q in (-1/2, 1/2], as a Fraction."""
    r = Fraction(num % q, q)
    return r - 1 if r > Fraction(1, 2) else r


def code(l, q, B):
    rs = [centered(4 * l * 64 ** j, q) for j in range(B + 1)]
    cs = [64 * rs[j] - rs[j + 1] for j in range(B)]
    return rs, cs


# 1. The code (c_0..c_{B-1}) of l: integers in [-32, 32], injective, zero only for l = 0,
#    and c_j != 0 forces |r_j| >= 1/128.
ok_int = ok_inj = ok_zero = ok_far = True
for q in (3, 5, 7, 63, 65, 99, 127, 255, 257, 1001, 4095, 4097, 12345):
    B = 0
    while 64 ** B < q:
        B += 1
    seen = {}
    for l in range(q):
        rs, cs = code(l, q, B)
        ok_int &= all(c.denominator == 1 and -32 <= c <= 32 for c in cs)
        key = tuple(int(c) for c in cs)
        ok_inj &= key not in seen
        seen[key] = l
        ok_zero &= (all(c == 0 for c in cs)) == (l == 0)
        ok_far &= all(abs(rs[j]) >= Fraction(1, 128) for j in range(B) if cs[j] != 0)
check(ok_int, "c_j = 64 r_j - r_{j+1} is an integer in [-32, 32]")
check(ok_inj, "the code determines l modulo q")
check(ok_zero, "the all-zero code belongs to l = 0 only")
check(ok_far, "a nonzero c_j gives |r_j| >= 1/128")

# 2. Sum over l != 0 of F(l)^m is at most (1 + 64 rho^m)^B - 1, on small moduli.
rho = cos(pi / 128)
ok = True
for q in (65, 255, 1001, 4097):
    B = 0
    while 64 ** B < q:
        B += 1
    for m in (1, 2, 5, 20):
        total = sum(prod(abs(cos(pi * 4 * l * 64 ** j / q)) for j in range(B)) ** m for l in range(1, q))
        ok &= total <= (1 + 64 * rho ** m) ** B - 1 + 1e-9
check(ok, "sum_{l != 0} F(l)^m <= (1 + 64 rho^m)^B - 1")


def frames_needed(q):
    B = 0
    while 64 ** B < q:
        B += 1
    m = 1
    while 64 * B * rho ** m >= log(2):
        m += 1
    return B, m


B, m = frames_needed(370861)
check(B == 4 and m * B >= 23, "for q = 370861 the bound gives B = 4 blocks of m frames, at least the 23 needed")


# 3. Direct reachability: m B frames reach every residue (checked by bit sets for small q).
def reach_all(q, frames):
    mask = (1 << q) - 1
    bits = 1
    for i in range(frames):
        c = 4 * pow(64, i, q) % q
        bits |= ((bits << c) | (bits >> (q - c))) & mask
    return bits == mask


ok = True
for q in (65, 255, 1001, 4097, 30031):
    B, m = frames_needed(q)
    ok &= reach_all(q, m * B)
check(ok, "m B frames from the bound reach every residue for five moduli")

# 4. The construction: N = odd part of lcm(1..x) with the power of 3 cut to 3^b;
#    the residue N modulo 3N gives N | h and v_3(h) = b; the last gate fixes the previous residue.
def odd_lcm(x, b):
    from math import lcm
    n = lcm(*range(1, x + 1))
    while n % 2 == 0:
        n //= 2
    while n % 3 == 0:
        n //= 3
    return n * 3 ** b


ok = True
for x, b in ((30, 2), (60, 3), (100, 1)):
    N = odd_lcm(x, b)
    for e in (4, 8):
        prev = pow(64, -1, 3 * N) * (N - e) % (3 * N)
        h = 64 * prev + e
        ok &= h % (3 * N) == N % (3 * N) and h % N == 0 and (h // N) % 3 == 1
check(ok, "64 h' + e = N mod 3N for h' = 64^{-1}(N - e); then N | h and 3N does not divide h")


def D(n):
    s, d = 0, 1
    while d * d <= n:
        if n % d == 0:
            s += d + (n // d if d * d != n else 0)
        d += 1
    return Fraction(s, n)


# D(64^k h) = (2 - 2^{-a-6k}) D(u) for h = 2^a u with a = v_2(e).
ok = True
for u in (15, 105, 3 * 5 * 7 * 11 * 13):
    for a in (2, 3):
        for k in range(3):
            ok &= D(64 ** k * 2 ** a * u) == (2 - Fraction(1, 2 ** (a + 6 * k))) * D(u)
check(ok, "D(64^k 2^a u) = (2 - 2^{-a-6k}) D(u)")

# Mertens: D(odd part of lcm(1..x)) / ((e^gamma/2) ln x) is close to 1 for moderate x.
gamma = 0.5772156649015329
ok = True
for x in (1000, 5000, 20000):
    sieve = bytearray([1]) * (x + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(x ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    val = 0.0
    for p in range(3, x + 1):
        if sieve[p]:
            pa = p
            while pa * p <= x:
                pa *= p
            val += log((p * pa - 1) / ((p - 1) * pa))
    ok &= abs(exp(val) / (exp(gamma) / 2 * log(x)) - 1) < 0.02
check(ok, "D(odd lcm(1..x)) = (e^gamma/2) ln x (1 + O(1/ln x)) for x = 10^3, 5 10^3, 2 10^4")

# 5. Ray minimum: divisor increments shrink by 64 per frame, ruler increments by less than 2.
ok = True
for T in (100, 10 ** 4, 10 ** 8):
    for k in range(0, 40):
        r1 = log(1 + 1 / (T + k))
        r2 = log(1 + 1 / (T + k + 1))
        ok &= r2 / r1 > 0.5
check(ok, "ln(1 + 1/(T+k+1)) / ln(1 + 1/(T+k)) > 1/2")

# 6. Moment bound: the local factor sum_j g_r(p^j) p^{-j} equals (1 - 1/p) sum_j D(p^j)^r p^{-j}
#    and lies between 1 and min((1-1/p)^{-r}, 1 + ((1-1/p)^{-r} - 1)/p).
ok = True
for p in (3, 5, 7, 11):
    for r in (1, 2, 3, 6):
        J = 60
        Dp = [sum(Fraction(1, p ** i) for i in range(j + 1)) for j in range(J + 1)]
        g = [Fraction(1)] + [Dp[j] ** r - Dp[j - 1] ** r for j in range(1, J + 1)]
        lhs = sum(g[j] / p ** j for j in range(J + 1))
        rhs = (1 - Fraction(1, p)) * sum(Dp[j] ** r / p ** j for j in range(J + 1))
        lim = (Fraction(p, p - 1)) ** r
        ok &= all(x >= 0 for x in g) and lhs == rhs + Dp[J] ** r / p ** (J + 1)
        ok &= lhs >= 1 and lhs <= lim and lhs <= 1 + (lim - 1) / p
check(ok, "local factors of the r-th moment lie in [1, min((1-1/p)^{-r}, 1 + ((1-1/p)^{-r}-1)/p)]")
print(f"PASS {checks} checks")
