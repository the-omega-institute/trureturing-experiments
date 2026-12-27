"""Checks for inserted-block-clicks.md. Standard library only. Prints PASS <n> checks.

The splicing identity for a repeated block, the modular permutation bookkeeping,
the conditional-expectation inequality on exact examples, and the cyclic
eight-state example.
"""
from fractions import Fraction
from itertools import permutations
import random

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


rng = random.Random(619)


def value(digits):
    v = 0
    for d in digits:
        v = 64 * v + d
    return v


# 1. (Q-1) q_j = a 64^(N+v) + b with a = (Q-1)A + B and b = (Q-1)F - 64^v B_r, for a prefix,
#    a d-periodic digit stream of N digits and a tail of v digits; |b| < 64^(d+v), 0 < a < 2 64^(u+d).
ok = True
for _ in range(3000):
    u, d, v = rng.randrange(0, 4), rng.randrange(1, 5), rng.randrange(0, 4)
    P = [rng.randrange(64) for _ in range(u)]
    W = [rng.randrange(64) for _ in range(d)]
    S = [rng.randrange(64) for _ in range(v)]
    N = rng.randrange(0, 20)
    stream = [W[i % d] for i in range(N)]
    A = value([1] + P)
    q = value([1] + P + stream + S)
    Q = 64 ** d
    B = value(W)
    r = N % d
    Br = value(W[r:] + W[:r])
    a = (Q - 1) * A + B
    b = (Q - 1) * value(S) - 64 ** v * Br
    ok &= (Q - 1) * q == a * 64 ** (N + v) + b and 0 < a < 2 * 64 ** (u + d) and abs(b) < 64 ** (d + v)
check(ok, "splicing identity (Q-1) q = a 64^(N+v) + b with bounded a, b (3000 random cases)")

# 2. A block acts on (q mod p, offset) as a permutation; the states sent to residue 0 by a fixed suffix
#    are one per offset.
ok = True
for p in (5, 7, 11, 13):
    for _ in range(50):
        ln = rng.randrange(1, 4)
        bvals = [rng.randrange(64 ** ln) for _ in range(3)]
        delta = rng.randrange(3)
        image = {((64 ** ln * qq + bvals[c]) % p, (c + delta) % 3) for qq in range(p) for c in range(3)}
        ok &= len(image) == 3 * p
        sl = rng.randrange(0, 3)
        svals = [rng.randrange(64 ** sl) for _ in range(3)]
        zeros = [(qq, c) for qq in range(p) for c in range(3) if (64 ** sl * qq + svals[c]) % p == 0]
        ok &= len(zeros) == 3
check(ok, "blocks permute (q mod p, offset); a suffix sends exactly one residue per offset to 0")

# 3. Conditional expectation inequality E(A) >= A/D for group averages of permutation conjugations (D = 8).
def mat_perm(perm):
    n = len(perm)
    return [[Fraction(1) if perm[j] == i else Fraction(0) for j in range(n)] for i in range(n)]


def mul(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]


def tr(X):
    return [list(r) for r in zip(*X)]


def psd(X):
    """Exact test of positive semidefiniteness by symmetric Gaussian elimination."""
    n = len(X)
    M = [row[:] for row in X]
    for k in range(n):
        if M[k][k] < 0:
            return False
        if M[k][k] == 0:
            if any(M[k][j] != 0 for j in range(k, n)):
                return False
            continue
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] -= f * M[k][j]
    return True


def group_closure(gens):
    n = len(gens[0])
    ident = tuple(range(n))
    seen = {ident}
    frontier = [ident]
    while frontier:
        g = frontier.pop()
        for h in gens:
            gh = tuple(h[g[i]] for i in range(n))
            if gh not in seen:
                seen.add(gh)
                frontier.append(gh)
    return list(seen)


ok = True
D = 8
gen_sets = [[(1, 2, 3, 4, 5, 6, 7, 0)], [(1, 0, 3, 2, 5, 4, 7, 6), (2, 3, 0, 1, 6, 7, 4, 5)], [(1, 2, 0, 3, 4, 5, 6, 7), (0, 1, 2, 4, 3, 5, 6, 7)]]
for gens in gen_sets:
    G = group_closure(gens)
    for _ in range(6):
        V = [[Fraction(rng.randrange(-3, 4)) for _ in range(2)] for _ in range(D)]
        A = mul(V, tr(V))
        E = [[Fraction(0)] * D for _ in range(D)]
        for g in G:
            Pm = mat_perm(g)
            X = mul(mul(Pm, A), tr(Pm))
            E = [[E[i][j] + X[i][j] / len(G) for j in range(D)] for i in range(D)]
        ok &= psd([[E[i][j] - A[i][j] / D for j in range(D)] for i in range(D)])
check(ok, "group averages of permutation conjugations satisfy E(A) >= A/8 on random rank-2 inputs")

# 3b. A non-unital example with a faithful non-uniform fixed state: measure in a basis of five states and
#     resample within two classes from w1 = (1/2, 1/3, 1/6) and w2 = (3/4, 1/4).  Phi is idempotent, so the
#     Cesaro projection is Phi itself; sigma = (w1 + w2)/2 has least eigenvalue 1/12.
w = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6), Fraction(3, 4), Fraction(1, 4)]
cls = [0, 0, 0, 1, 1]
mu = min(w[i] / 2 for i in range(5))
check(mu == Fraction(1, 12), "least eigenvalue of the fixed state is 1/12")
ok = True
for _ in range(200):
    v = [Fraction(rng.randrange(-5, 6)) for _ in range(5)]
    A = [[v[i] * v[j] for j in range(5)] for i in range(5)]
    s_c = [sum(v[j] ** 2 for j in range(5) if cls[j] == c) for c in (0, 1)]
    E = [[(s_c[cls[i]] * w[i] if i == j else Fraction(0)) for j in range(5)] for i in range(5)]
    ok &= psd([[E[i][j] - mu * A[i][j] for j in range(5)] for i in range(5)])
check(ok, "E(vv*) >= mu vv* for the resampling channel (200 random integer vectors)")

# 3c. The density bound: (m - c)/(m/mu - c) with c = theta mu p increases in m and equals mu(1-theta)/(1-theta mu) at m = mu p.
ok = True
for mu_ in (Fraction(1, 8), Fraction(1, 12), Fraction(2, 5)):
    for th in (Fraction(1, 10), Fraction(1, 2), Fraction(9, 10)):
        for p_ in (Fraction(1, 3), Fraction(1)):
            c = th * mu_ * p_
            f = lambda m: (m - c) / (m / mu_ - c)
            ok &= f(mu_ * p_) == mu_ * (1 - th) / (1 - th * mu_)
            ok &= f(mu_ * p_) <= f(mu_ * p_ * Fraction(3, 2)) <= f(p_)
check(ok, "lower density bound mu(1-theta)/(1-theta mu) at the least admissible mean, and monotone in the mean")

# 4. The cyclic shift on eight orthogonal states: clicks exactly at multiples of 8, average 1/8.
shift = (1, 2, 3, 4, 5, 6, 7, 0)
state = 0
clicks = []
for i in range(800):
    clicks.append(1 if state == 0 else 0)
    state = shift[state]
check(sum(clicks) == 100 and all(clicks[i] == (i % 8 == 0) for i in range(800)), "cyclic shift: click probability 1 exactly when 8 | i")

# 5. Orbits grow: K+1 increasing addresses under repetition of one block are distinct modulo every larger prime.
blk = [5, 17]
addr = [1]
for _ in range(6):
    x = addr[-1]
    for dgt in blk:
        x = 64 * x + dgt
    addr.append(x)
def is_prime(n):
    # Miller-Rabin with the first 13 prime bases: deterministic below 3.3 10^24.
    if n < 2:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for b in bases:
        if n % b == 0:
            return n == b
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for b in bases:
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


check(addr[-1] < 33 * 10 ** 23, "addresses stay in the deterministic Miller-Rabin range")
p = addr[-1] + 1
while not is_prime(p):
    p += 1
check(len({a % p for a in addr}) == len(addr) and all(x < y for x, y in zip(addr, addr[1:])), "increasing addresses are distinct modulo a prime above them")
print(f"PASS {checks} checks")
