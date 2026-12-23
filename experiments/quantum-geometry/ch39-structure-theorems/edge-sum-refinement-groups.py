#!/usr/bin/env python3
"""Replay of the finite evidence for the groups of the edge-sum refinement matrices.

Notation (see edge-sum-refinement-groups.md):
  C_k = I + e_k (1 - e_k)^T   corner step k (row k of the identity replaced by ones)
  M0  = J - I                 centre step
  N   = 2(n-1),  T = {t_0, ..., t_n} mod N with t_0 = 1, t_k = 1 + (n-1) e_k
  Gamma_n = <C_1, ..., C_n>

Sections
  A  the refinement of a triangle and the matrices; identities
  B  explicit words in the C_k
  C  the proof of Theorem A run as an algorithm
  D  orbits, index formula, level
  E  coset enumeration and orders of finite images of Gamma_n
  F  the groups with transposes
  G  the groups with the centre step and the column swap

Exact integer and rational arithmetic, standard library only, no input files.
Random choices use a fixed seed and only select test elements or speed up a
search; every order below is a lower bound from an explicit stabiliser chain
that is compared with an upper bound proved in the note.
"""
import itertools
import random
import sys
from collections import deque
from fractions import Fraction
from math import factorial, gcd, prod

RNG = random.Random(20261223)
CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}", flush=True)


# ------------------------------------------------------------------ matrices
def ident(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mul(A, B, m=0):
    cols = tuple(zip(*B))
    if m:
        return tuple(tuple(sum(map(int.__mul__, r, c)) % m for c in cols) for r in A)
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in cols) for r in A)


def word(*ms):
    out = ms[0]
    for x in ms[1:]:
        out = mul(out, x)
    return out


def act(A, v, m=0):
    if m:
        return tuple(sum(map(int.__mul__, r, v)) % m for r in A)
    return tuple(sum(x * y for x, y in zip(r, v)) for r in A)


def tr(A):
    return tuple(zip(*A))


def rank1(v, f, s=1):
    """I + s v f^T"""
    n = len(v)
    return tuple(tuple((i == j) + s * v[i] * f[j] for j in range(n)) for i in range(n))


def e(n, *pairs):
    v = [0] * n
    for i, c in pairs:
        v[i] += c
    return tuple(v)


def one(n):
    return (1,) * n


def phi(n, k):
    return tuple(int(i != k) for i in range(n))


def C(n, k):
    return rank1(e(n, (k, 1)), phi(n, k))


def Ci(n, k):
    return rank1(e(n, (k, 1)), phi(n, k), -1)


def E(n, i, j, a=1):
    return rank1(e(n, (i, 1)), e(n, (j, 1)), a)


def M0(n):
    return tuple(tuple(int(i != j) for j in range(n)) for i in range(n))


def swap(n, i=0, j=1):
    p = list(range(n))
    p[i], p[j] = j, i
    return tuple(tuple(int(p[r] == c) for c in range(n)) for r in range(n))


def det(A):
    A = [[Fraction(x) for x in r] for r in A]
    n, d = len(A), Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p], d = A[p], A[c], -d
        d *= A[c][c]
        for r in range(c + 1, n):
            q = A[r][c] / A[c][c]
            for k in range(c, n):
                A[r][k] -= q * A[c][k]
    return d


def inverse(A):
    n = len(A)
    M = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        d = M[c][c]
        M[c] = [x / d for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return tuple(tuple(r[n:]) for r in M)


def reduce_mod(A, m):
    """reduction of a rational matrix whose denominators are prime to m"""
    return tuple(tuple(Fraction(x).numerator * pow(Fraction(x).denominator, -1, m) % m for x in r) for r in A)


# ------------------------------------------------------------------ T and arithmetic functions
def Tset(n):
    N = 2 * (n - 1)
    return [tuple(1 % N for _ in range(n))] + [tuple((1 + (n - 1) * (i == k)) % N for i in range(n)) for k in range(n)]


def perm_on_T(g):
    n = len(g)
    N = 2 * (n - 1)
    T = Tset(n)
    idx = {t: i for i, t in enumerate(T)}
    out = [idx.get(act(g, t, N)) for t in T]
    return None if None in out or len(set(out)) != n + 1 else out


def factorint(m):
    out, q = {}, 2
    while m > 1:
        while m % q == 0:
            out[q] = out.get(q, 0) + 1
            m //= q
        q += 1
    return out


def order_GL(n, m):
    return prod(p ** ((a - 1) * n * n) * prod(p ** n - p ** i for i in range(n)) for p, a in factorint(m).items())


def units(m):
    return sum(gcd(a, m) == 1 for a in range(1, m + 1))


def order_SL(n, m):
    return order_GL(n, m) // units(m)


def jordan(n, m):
    out = m ** n
    for p in factorint(m):
        out = out // p ** n * (p ** n - 1)
    return out


def two_part(a):
    r = 0
    while a % 2 == 0:
        a //= 2
        r += 1
    return r, a


def index_formula(n):
    r, m = two_part(n - 1)
    return order_SL(n, 2) // factorial(n + 1) * 2 ** (r * n) * jordan(n, m)


# ------------------------------------------------------------------ closure and stabiliser chains
def closure(gens, m):
    """the monoid generated modulo m; it is a group when the generators are invertible mod m"""
    gens = [reduce_mod(g, m) for g in gens]
    seen = {ident(len(gens[0]))}
    todo = list(seen)
    while todo:
        A = todo.pop()
        for g in gens:
            B = mul(g, A, m)
            if B not in seen:
                seen.add(B)
                todo.append(B)
    return seen


class Chain:
    """Stabiliser chain for a subgroup G of GL_n(Z/m) acting on the columns e_1, ..., e_n.
    Generators stored at level k fix e_1, ..., e_k.  size() is the product of the orbit
    lengths found so far, hence a lower bound for |G|."""

    def __init__(self, n, m):
        self.n, self.m = n, m
        self.gens = [[] for _ in range(n)]
        self.orbit = [{ident(n)[k]: None} for k in range(n)]

    def add(self, k, g):
        pair = (g, reduce_mod(inverse(g), self.m))
        self.gens[k].append(pair)
        for lvl in range(k + 1):
            orbit = self.orbit[lvl]
            allgens = [p for later in self.gens[lvl:] for p in later]
            todo = deque()
            for v in list(orbit):
                w = act(g, v, self.m)
                if w not in orbit:
                    orbit[w] = (pair[1], v)
                    todo.append(w)
            while todo:
                v = todo.popleft()
                for a, b in allgens:
                    w = act(a, v, self.m)
                    if w not in orbit:
                        orbit[w] = (b, v)
                        todo.append(w)

    def sift(self, g):
        """reduce g along the chain; store a new generator if it leaves a known orbit"""
        for k in range(self.n):
            v = tuple(r[k] for r in g)
            if v not in self.orbit[k]:
                self.add(k, g)
                return True
            while self.orbit[k][v] is not None:
                b, v = self.orbit[k][v]
                g = mul(b, g, self.m)
        return False

    def size(self):
        return prod(len(o) for o in self.orbit)


def order_found(gens, m, target):
    """lower bound for the order of the image mod m; the search stops at the target"""
    n = len(gens[0])
    gens = [reduce_mod(g, m) for g in gens]
    chain = Chain(n, m)
    pool = [(g, reduce_mod(inverse(g), m)) for g in gens] * (1 + 8 // len(gens))
    for g in gens:
        chain.sift(g)
    acc, idle = pool[0][0], 0
    while chain.size() < target and idle < 60:
        i, j = RNG.sample(range(len(pool)), 2)
        a, b = pool[i], pool[j]
        if RNG.random() < 0.5:
            b = (b[1], b[0])
        pool[i] = (mul(a[0], b[0], m), mul(b[1], a[1], m))
        acc = mul(acc, pool[i][0], m)
        idle = 0 if chain.sift(acc) else idle + 1
    return chain.size()


# ------------------------------------------------------------------ Todd-Coxeter
def coset_enumeration(n, transposes, limit):
    """cosets of <C_k> (or <C_k, C_k^T>) over generators x_ij and the Steinberg relations,
    all of which hold for x_ij = E_ij(1) in SL_n(Z).  The number returned is therefore an upper
    bound for the index in SL_n(Z).  HLT method; returns None if the limit is exceeded."""
    pairs = list(itertools.permutations(range(n), 2))
    num = {p: 2 * i for i, p in enumerate(pairs)}       # odd numbers are the inverses
    K = 2 * len(pairs)
    rel = []
    for (i, j), a in num.items():
        for (k, l), b in num.items():
            if j == k and i != l:
                rel.append([a, b, a ^ 1, b ^ 1, num[i, l] ^ 1])
            elif j != k and i != l and a < b:
                rel.append([a, b, a ^ 1, b ^ 1])
    rel.append([num[0, 1], num[1, 0] ^ 1, num[0, 1]] * 4)
    sub = [[num[k, j] for j in range(n) if j != k] for k in range(n)]
    if transposes:
        sub += [[num[j, k] for j in range(n) if j != k] for k in range(n)]
    table, parent = [[-1] * K], [0]

    def find(c):
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    def merge(a, b):
        queue = deque([(a, b)])
        while queue:
            x, y = queue.popleft()
            x, y = find(x), find(y)
            if x == y:
                continue
            if x > y:
                x, y = y, x
            parent[y] = x
            for g in range(K):
                d = table[y][g]
                if d < 0:
                    continue
                table[y][g] = -1
                if table[d][g ^ 1] == y:
                    table[d][g ^ 1] = -1
                xx, dd = find(x), find(d)
                if table[xx][g] >= 0:
                    queue.append((table[xx][g], dd))
                elif table[dd][g ^ 1] >= 0:
                    queue.append((table[dd][g ^ 1], xx))
                else:
                    table[xx][g], table[dd][g ^ 1] = dd, xx

    def scan(c, w):
        f = b = find(c)
        i, j = 0, len(w) - 1
        while True:
            while i <= j and table[f][w[i]] >= 0:
                f = find(table[f][w[i]])
                i += 1
            if i > j:
                if f != b:
                    merge(f, b)
                return
            while j >= i and table[b][w[j] ^ 1] >= 0:
                b = find(table[b][w[j] ^ 1])
                j -= 1
            if j < i:
                if f != b:
                    merge(f, b)
                return
            if i == j:
                table[f][w[i]], table[b][w[i] ^ 1] = b, f
                return
            new = len(table)
            table.append([-1] * K)
            parent.append(new)
            table[f][w[i]], table[new][w[i] ^ 1] = new, f

    for w in sub:
        scan(0, w)
    c = 0
    while c < len(table):
        if len(table) > limit:
            return None
        for r in rel:
            if parent[c] != c:
                break
            scan(c, r)
        if parent[c] == c:
            for g in range(K):
                if table[c][g] < 0:
                    new = len(table)
                    table.append([-1] * K)
                    parent.append(new)
                    table[c][g], table[new][g ^ 1] = new, c
        c += 1
    alive = [c for c in range(len(table)) if parent[c] == c]

    def run(c, w):
        for g in w:
            c = table[c][g]
        return c

    closed = all(run(c, r) == c for c in alive for r in rel) and all(run(0, w) == 0 for w in sub)
    return len(alive) if closed else -1


# ------------------------------------------------------------------ explicit words (section 5 of the note)
def U(n, i, j):
    return word(C(n, j), C(n, i), Ci(n, j))


def Uinv(n, i, j):
    return word(C(n, j), Ci(n, i), Ci(n, j))


def closed_form(n, name):
    kind, *a = name
    if kind == "C":
        return C(n, a[0])
    if kind == "C2":                                   # I + 2 e_k phi_k^T
        return rank1(e(n, (a[0], 1)), phi(n, a[0]), 2)
    if kind == "X":                                    # I + 2 e_k (e_i - e_j)^T
        k, i, j = a
        return rank1(e(n, (k, 1)), e(n, (i, 1), (j, -1)), 2)
    if kind == "Y":                                    # I + 2 (e_i - e_j) phi_k^T
        i, j, k = a
        return rank1(e(n, (i, 1), (j, -1)), phi(n, k), 2)
    if kind == "Z":                                    # I + 2 * 1 (e_i - e_j)^T
        i, j = a
        return rank1(one(n), e(n, (i, 1), (j, -1)), 2)
    i, j, k = a                                        # F: e_i -> -e_i, e_j -> -e_j, e_k -> e_k + 2e_i + 2e_j
    F = [list(r) for r in ident(n)]
    F[i][i] = F[j][j] = -1
    F[i][k] = F[j][k] = 2
    return tuple(map(tuple, F))


def as_word(n, name):
    """the same matrix multiplied out from the C_k and their inverses"""
    kind, *a = name
    if kind == "C2":
        return word(C(n, a[0]), C(n, a[0]))
    if kind == "X":
        k, i, j = a
        return word(U(n, i, j), C(n, k), Uinv(n, i, j), Ci(n, k))
    if kind == "Y":
        i, j, k = a
        V, Vi = word(Ci(n, j), C(n, i), C(n, j)), word(Ci(n, j), Ci(n, i), C(n, j))
        return word(Vi, Ci(n, k), V, C(n, k))
    if kind == "Z":
        i, j = a
        return word(U(n, j, i), U(n, j, i), *[as_word(n, ("X", k, i, j)) for k in range(n) if k not in (i, j)])
    i, j, k = a
    W = mul(U(n, i, j), U(n, j, k))
    return word(as_word(n, ("X", k, i, j)), U(n, j, i), U(n, j, i), W, W, W)


def power(n, name, p):
    m = closed_form(n, name)
    if name[0] == "F":                                 # an involution
        return m if p % 2 else ident(n)
    return tuple(tuple((i == j) + p * (m[i][j] - (i == j)) for j in range(n)) for i in range(n))


# ------------------------------------------------------------------ the proof of Theorem A as an algorithm
class ProofError(Exception):
    pass


def need(cond, what):
    if not cond:
        raise ProofError(what)


class Reducer:
    """left multiplication of a matrix (or a column, stored as n x 1) by recorded words"""

    def __init__(self, n, x):
        self.n, self.x, self.log = n, x, []

    def do(self, name, p=1):
        if p:
            self.x = mul(power(self.n, name, p), self.x)
            self.log.append((name, p))


def even_euclid(red, coords, base, col):
    """Lemma 2(i) for the coordinates x_k - x_base (k in coords) of column col"""
    y = lambda k: red.x[k][col] - red.x[base][col]
    while True:
        nz = [k for k in coords if y(k)]
        j = min(nz, key=lambda k: abs(y(k)))
        big = [i for i in nz if abs(y(i)) > abs(y(j))]
        if not big:
            break
        for i in big:
            a, b = y(i), y(j)
            q = (2 * abs(a) + 2 * abs(b)) // (4 * abs(b))          # nearest integer to |a| / 2|b|, at least 1
            q = max(q, 1) * (1 if (a > 0) == (b > 0) else -1)
            red.do(("X", i, j, base), -q)
            need(abs(y(i)) < abs(a), "Euclid decreases")
    need(all(abs(y(k)) <= 1 for k in coords), "primitive vector reduces to 0, +1, -1")
    supp = [k for k in coords if y(k)]
    if len(supp) == 1 and y(supp[0]) == -1:
        red.do(("F", supp[0], next(k for k in coords if k != supp[0]), base))
    for i in supp:
        if y(i) == -1:
            j = next(k for k in supp if k != i)
            red.do(("X", i, j, base), y(j))
    need(all(y(k) == int(k in supp) for k in coords), "indicator of the odd support")
    return supp


def column(v):
    return tuple((a,) for a in v)


def canonical(n, v):
    """Proposition 3(ii): carry v to the 0/1 representative of its class mod 2 (up to the vector 1)"""
    red = Reducer(n, column(v))
    par = v[n - 1] % 2
    supp = even_euclid(red, list(range(n - 1)), n - 1, 0)
    shift = red.x[n - 1][0] - par
    need(shift % 2 == 0, "even translation")
    red.do(("Z", supp[0], n - 1), -shift // 2)
    return red.log, tuple(a for a, in red.x)


def inverse_log(log):
    return [(name, p if name[0] == "F" else -p) for name, p in reversed(log)]


def to_one(n, x):
    """Proposition 4: words carrying the primitive vector x = 1 mod 2(n-1) to 1"""
    N, log = 2 * (n - 1), []
    need(all((a - 1) % N == 0 for a in x), "x = 1 mod N")
    z = tuple((a - 1) // N for a in x)

    def apply(items):
        nonlocal z
        for name, p in items:
            y = act(power(n, name, p), tuple(1 + N * a for a in z))
            need(all((a - 1) % N == 0 for a in y), "stays 1 mod N")
            z = tuple((a - 1) // N for a in y)
            log.append((name, p))

    content = gcd(*[a - z[-1] for a in z])
    if content == 0:
        need(not any(z), "x = 1")
        return log
    eps = z[-1]
    items, u = canonical(n, tuple((a - eps) // content for a in z))
    apply(items)
    need(z == tuple(eps + content * a for a in u), "normal form")
    i = next(k for k in range(n) if u[k] % 2)
    j = next(k for k in range(n) if u[k] % 2 == 0)
    k = next(k for k in range(n) if k not in (i, j))
    apply([(("Y", i, j, k), 1)])
    need(gcd(*[a - z[-1] for a in z]) == 1, "step 1 makes z primitive modulo 1")
    k = next(k for k in range(n) if (sum(z) - z[k]) % 2 == 0)
    star, sign = [0] * n, 1
    for l in range(n):
        if z[l] % 2:
            star[l] = 1 if l == k else sign
            sign = sign if l == k else -sign
    need(sum(star) - star[k] == 0, "phi_k . z* = 0")
    (l1, c1), (l2, c2) = canonical(n, z), canonical(n, tuple(star))
    need(c1 == c2, "same class mod 2")
    apply(l1)
    apply(inverse_log(l2))
    need(z == tuple(star), "z moved to z*")
    others = [i for i in range(n) if i != k]
    moves = [(("C2", k), -star[k])] + [(("Y", i, others[0], k), -star[i]) for i in others[1:]]
    apply([(name, p) for name, p in moves if p])
    need(not any(z), "arrived at 1")
    return log


def factor(g):
    """write g in Stab(T) as a list of (name, power) with product g"""
    n = len(g)
    red = Reducer(n, g)
    need(perm_on_T(g) is not None, "g T = T")
    while True:
        p = perm_on_T(red.x)
        if p == list(range(n + 1)):
            break
        k = p.index(0) or next(q for q in range(1, n + 1) if p[q] != q)
        red.do(("C", k - 1), -1)
    for name, p in to_one(n, act(red.x, one(n))):
        red.do(name, p)
    need(act(red.x, one(n)) == one(n), "fixes 1")
    for c in range(n - 2):
        need(even_euclid(red, list(range(c, n - 1)), n - 1, c) == [c], "column of the quotient")
    for c in range(1, n - 1):
        for i in range(c):
            red.do(("X", i, c, n - 1), -(red.x[i][c] - red.x[n - 1][c]) // 2)
    c = [red.x[0][k] - (k == 0) for k in range(n)]
    need(sum(c) == 0 and red.x == rank1(one(n), tuple(c)), "translation part")
    for k in range(n - 1):
        red.do(("Z", k, n - 1), -c[k] // 2)
    need(red.x == ident(n), "reduced to the identity")       # m_s ... m_1 g = I
    return inverse_log(red.log)[::-1]                          # g = m_1^-1 ... m_s^-1


def factors_correctly(g):
    try:
        out = ident(len(g))
        for name, p in factor(g):
            out = mul(out, power(len(g), name, p))
        return out == g
    except ProofError:
        return False


def random_stabiliser_element(n):
    """element of Stab(T) with entries at most 4000, built from conjugates of E_ij(N),
    a lift of an element of Gamma_{n-1}(2) and one corner step"""
    N = 2 * (n - 1)

    def pair(size, steps, c):
        A = B = ident(size)
        for _ in range(steps):
            i, j = RNG.sample(range(size), 2)
            q = c * RNG.choice((-2, -1, 1, 2))
            A, B = mul(A, E(size, i, j, q)), mul(E(size, i, j, -q), B)
        return A, B

    while True:
        g = ident(n)
        for _ in range(2):
            A, B = pair(n, 3, 1)
            i, j = RNG.sample(range(n), 2)
            g = word(g, A, E(n, i, j, RNG.choice((-1, 1)) * N), B)
        K, _ = pair(n - 1, 3, 2)
        rows = [r + (1 - sum(r),) for r in K] + [(0,) * (n - 1) + (1,)]
        g = word(g, tuple(rows), C(n, RNG.randrange(n)))
        if max(abs(a) for r in g for a in r) <= 4000:
            return g


# ================================================================== sections
def section_A():
    root = tuple(e(3, (k, 1)) for k in range(3))
    add = lambda a, b: tuple(map(sum, zip(a, b)))
    steps = [C(3, 0), C(3, 1), C(3, 2), M0(3)]
    level, good = [(root, ident(3))], True
    for _ in range(5):
        nxt = []
        for (a, b, c), P in level:
            kids = [(a, add(a, b), add(a, c)), (add(a, b), b, add(b, c)), (add(a, c), add(b, c), c),
                    (add(b, c), add(c, a), add(a, b))]
            nxt += [(kid, mul(P, s)) for kid, s in zip(kids, steps)]
        level = nxt
        good &= all(tr(P) == cell for cell, P in level)
    check("A  n=3: the columns of every cell of depth 1..5 are the product of its step matrices (1364 cells)", good)
    for n in range(2, 11):
        T = Tset(n)
        good = len(set(T)) == n + 1 and det(M0(n)) == (-1) ** (n - 1) * (n - 1)
        for k in range(n):
            want = list(range(n + 1))
            want[0], want[k + 1] = k + 1, 0
            good &= mul(C(n, k), Ci(n, k)) == ident(n) and det(C(n, k)) == 1
            good &= mul(M0(n), C(n, k)) == mul(tr(C(n, k)), M0(n))
            good &= perm_on_T(C(n, k)) == want
        check(f"A  n={n}: det M0 = (-1)^(n-1)(n-1), M0 C_k = C_k^T M0, C_k acts on the n+1 points of T as (0 k)", good)


def section_B():
    for n in range(3, 9):
        count, good = 0, True
        for i, j in itertools.permutations(range(n), 2):
            good &= U(n, i, j) == rank1(e(n, (i, 1), (j, 1)), e(n, (j, 1), (i, -1)))
            good &= mul(U(n, i, j), U(n, j, i)) == ident(n)
            names = [("Z", i, j)]
            for k in range(n):
                if k not in (i, j):
                    names += [("X", k, i, j), ("Y", i, j, k), ("F", i, j, k)]
            good &= all(as_word(n, nm) == closed_form(n, nm) for nm in names)
            count += 2 + len(names)
        good &= all(as_word(n, ("C2", k)) == closed_form(n, ("C2", k)) for k in range(n))
        check(f"B  n={n}: {count + n} words U, X, Y, Z, F, C^2 in the C_k equal their closed forms", good)


def section_C():
    # Schreier generators for the stabiliser of T in SL_3(Z), which is generated by the E_ij(1)
    n, N = 3, 4
    gens = [E(3, i, j) for i, j in itertools.permutations(range(3), 2)]
    start = frozenset(Tset(3))
    rep, todo = {start: ident(3)}, deque([start])
    while todo:
        S = todo.popleft()
        for g in gens:
            R = frozenset(act(g, v, N) for v in S)
            if R not in rep:
                rep[R] = mul(g, rep[S])
                todo.append(R)
    total = good = 0
    for S, t in rep.items():
        for g in gens:
            R = frozenset(act(g, v, N) for v in S)
            h = mul(tuple(tuple(int(x) for x in r) for r in inverse(rep[R])), mul(g, t))
            total += 1
            good += factors_correctly(h)
    check("C  n=3: orbit of T under SL_3(Z) has 56 sets, so [SL_3(Z) : Stab T] = 56", len(rep), 56)
    check(f"C  n=3: all {total} Schreier generators of Stab T are explicit words in C_1, C_2, C_3, so Stab T = Gamma_3",
          (total, good), (336, 336))
    for n, reps in ((3, 60), (4, 40), (5, 25), (6, 15), (7, 8), (8, 5), (9, 3)):
        good = sum(factors_correctly(random_stabiliser_element(n)) for _ in range(reps))
        check(f"C  n={n}: {reps} seeded random elements of Stab T (entries at most 4000) factored and multiplied back", good, reps)
    for n, R, expected in ((3, 5, 1249), (4, 2, 621), (5, 1, 241)):
        count = good = 0
        for z in itertools.product(range(-R, R + 1), repeat=n):
            x = tuple(1 + 2 * (n - 1) * a for a in z)
            if gcd(*x) == 1:
                count += 1
                try:
                    to_one(n, x)
                    good += 1
                except ProofError:
                    pass
        check(f"C  n={n}: every primitive 1+2(n-1)z with |z_i| <= {R} is carried to 1 ({expected} vectors)",
              (count, good), (expected, expected))


def orbit_of_T(n):
    N = 2 * (n - 1)
    idx = list(itertools.permutations(range(n), 2))
    start = frozenset(Tset(n))
    seen, todo = {start}, [start]
    while todo:
        S = todo.pop()
        for i, j in idx:
            R = frozenset(v[:i] + ((v[i] + v[j]) % N,) + v[i + 1:] for v in S)
            if R not in seen:
                seen.add(R)
                todo.append(R)
    return len(seen)


def orbit_of_one(n):
    """orbit of 1 mod 2(n-1) under Gamma(2) = <E_ij(2), sign pairs>"""
    N = 2 * (n - 1)
    start = (1 % N,) * n
    seen, todo = {start}, [start]
    while todo:
        v = todo.pop()
        for i, j in itertools.permutations(range(n), 2):
            for w in (v[:i] + ((v[i] + 2 * v[j]) % N,) + v[i + 1:],
                      tuple(-a % N if k in (i, j) else a for k, a in enumerate(v))):
                if w not in seen:
                    seen.add(w)
                    todo.append(w)
    return len(seen)


def section_D():
    check("D  index formula for n = 2, 3, 4, 5", [index_formula(n) for n in range(2, 6)], [1, 56, 13440, 14221312])
    check("D  n=4: orbit of T under SL_4(Z) has 13440 sets", orbit_of_T(4), 13440)
    for n, size in ((2, 1), (3, 8), (4, 80), (5, 1024), (6, 15624)):
        r, m = two_part(n - 1)
        got = orbit_of_one(n)
        check(f"D  n={n}: orbit of 1 mod {2 * (n - 1)} under Gamma(2) has 2^(rn) J_n(m) = {size} points",
              (got, 2 ** (r * n) * jordan(n, m)), (size, size))
    for n in range(2, 8):
        check(f"D  n={n}: Gamma_n mod 2 has order (n+1)! = {factorial(n + 1)}",
              len(closure([C(n, k) for k in range(n)], 2)), factorial(n + 1))
    good = all((perm_on_T(E(n, 0, 1, d)) is not None) == (d % (2 * (n - 1)) == 0)
               for n in range(3, 31) for d in range(1, 4 * (n - 1) + 1))
    check("D  E_12(d) preserves T exactly when 2(n-1) divides d (n = 3..30, d <= 4(n-1))", good)


def section_E():
    check("E  coset enumeration: [SL_3(Z) : Gamma_3] <= 56", coset_enumeration(3, False, 10 ** 5), 56)
    check("E  coset enumeration: [SL_4(Z) : Gamma_4] <= 13440", coset_enumeration(4, False, 10 ** 6), 13440)
    elem = [E(3, i, j) for i, j in itertools.permutations(range(3), 2)]
    full, image = closure(elem, 4), closure([C(3, k) for k in range(3)], 4)
    T = set(Tset(3))
    stab = {g for g in full if {act(g, t, 4) for t in T} == T}
    check("E  n=3 mod 4: |SL_3(Z/4)|, |image of Gamma_3|, |Stab T|", (len(full), len(image), len(stab)), (43008, 768, 768))
    check("E  n=3 mod 4: the image of Gamma_3 equals Stab T", image == stab)
    check("E  n=3 mod 3: words in C_1, C_2, C_3 without inverses give all of SL_3(Z/3)",
          len(closure([C(3, k) for k in range(3)], 3)), order_SL(3, 3))
    table = [(2, 4, 1), (2, 6, 1), (3, 5, 1), (3, 7, 1), (3, 9, 1), (3, 15, 1), (3, 2, 7), (3, 8, 56), (3, 12, 56),
             (4, 2, 168), (4, 4, 168), (4, 3, 80), (4, 9, 80), (4, 6, 13440), (4, 5, 1),
             (5, 2, 13888), (5, 4, 444416), (5, 8, 14221312), (5, 3, 1), (6, 2, index_formula(6) // 15624)]
    for n, m, index in table:
        target = order_SL(n, m) // index
        check(f"E  n={n} mod {m}: image of Gamma_n has order {target}, index {index} in SL_{n}(Z/{m})",
              order_found([C(n, k) for k in range(n)], m, target), target)


def even_set_model(n):
    """For even n identify F_2^n with even subsets of {0..n, inf} modulo complement by e_k -> {0,k}
    and test the permutations claimed for C_k, C_k^T, M0 and the coordinate swaps."""
    inf = n + 1
    omega = frozenset(range(n + 2))

    def cls(S):
        return min(tuple(sorted(S)), tuple(sorted(omega - S)))

    def subset(v):
        S = frozenset()
        for k in range(n):
            if v[k] % 2:
                S = S ^ {0, k + 1}
        return S

    def acts_as(A, a, b):
        ex = {a: b, b: a}
        return all(cls(subset(act(A, ident(n)[k], 2))) == cls(frozenset(ex.get(x, x) for x in (0, k + 1))) for k in range(n))

    good = all(acts_as(C(n, k), 0, k + 1) and acts_as(tr(C(n, k)), k + 1, inf) for k in range(n))
    good &= acts_as(M0(n), 0, inf)
    return good and all(acts_as(swap(n, i, j), i + 1, j + 1) for i in range(n) for j in range(i))


def section_F():
    good = all(word(Ci(n, i), tr(C(n, j)), C(n, i), tr(Ci(n, j))) == E(n, i, j, -(n - 2))
               for n in range(3, 11) for i, j in itertools.permutations(range(n), 2))
    check("F  C_i^-1 C_j^T C_i C_j^-T = E_ij(-(n-2)) for n = 3..10", good)
    check("F  n=3: C_1^-1 C_2^T C_1 = E_32(1)", word(Ci(3, 0), tr(C(3, 1)), C(3, 0)), E(3, 2, 1))
    for n, index in ((3, 1), (4, 28)):
        check(f"F  coset enumeration: <C_k, C_k^T> has index at most {index} in SL_{n}(Z)", coset_enumeration(n, True, 10 ** 5), index)
    for n in (4, 6, 8):
        check(f"F  n={n}: C_k, C_k^T, M0, coordinate swaps act on even subsets of n+2 points as (0 k), (k inf), (0 inf), (i j)",
              even_set_model(n))
        form = lambda A: mul(mul(tr(A), M0(n)), A, 2)
        good = all(form(A) == M0(n) for k in range(n) for A in (C(n, k), tr(C(n, k))))
        check(f"F  n={n}: x^T M0 y mod 2 is preserved by all C_k, C_k^T and not by E_12(1)",
              (good, form(E(n, 0, 1)) == M0(n)), (True, False))
    for n, order in ((3, 168), (4, 720), (5, order_SL(5, 2)), (6, factorial(8)), (7, order_SL(7, 2)), (8, factorial(10))):
        gens = [C(n, k) for k in range(n)]
        check(f"F  n={n} mod 2: <C_k, C_k^T> has order {order}", order_found(gens + [tr(g) for g in gens], 2, order), order)
    check("F  n=4: |SL_4(F_2)| / 6! = 28", order_SL(4, 2) // factorial(6), 28)


def commutator(P, Q, Pi, Qi):
    return word(P, Q, Pi, Qi)


def section_G():
    for n in range(3, 9):
        c = 1 if n % 2 else 2
        i, j, k = 0, 1, 2
        v, M, Mi, good = e(n, (i, 1), (j, -1)), M0(n), inverse(M0(n)), True
        P = Q = ident(n)
        for t in range(1, 6):
            P, Q = mul(P, M), mul(Q, Mi)
            s = (Fraction(1, (n - 1) ** t) - (-1) ** t) / n
            numerator = s * (n - 1) ** t
            good &= numerator.denominator == 1 and int(numerator) % (n - 1) == 1 % (n - 1)
            good &= word(P, rank1(v, e(n, (k, 1)), c), Q, rank1(v, e(n, (k, 1)), -c)) == rank1(v, one(n), (-1) ** t * c * s)
            r = Fraction(1, (n - 1) ** t)
            step1 = commutator(rank1(v, one(n), c * r), E(n, i, k, c), rank1(v, one(n), -c * r), E(n, i, k, -c))
            good &= step1 == rank1(v, e(n, (k, 1)), c * c * r)
            step2 = commutator(E(n, j, i, c), step1, E(n, j, i, -c), rank1(v, e(n, (k, 1)), -c * c * r))
            good &= step2 == E(n, j, k, c ** 3 * r)
        check(f"G  n={n}: the words of the proof of Theorem C give E_jk(c^3/(n-1)^t) for t = 1..5, c = {c}", good)
    for n, m in ((2, 5), (3, 3), (3, 5), (3, 7), (3, 9), (3, 15), (4, 2), (4, 5), (4, 8), (4, 10), (5, 3), (6, 2), (6, 3)):
        D = int(det(M0(n)))
        for with_swap in (False, True):
            dets = {1 % m}
            while True:
                more = dets | {x * D % m for x in dets} | ({-x % m for x in dets} if with_swap else set())
                if more == dets:
                    break
                dets = more
            order = order_SL(n, m) * len(dets)
            if n % 2 == 0 and n > 2 and m % 2 == 0:       # extra condition: reduction mod 2 in S_{n+2}
                order = order // order_SL(n, 2) * factorial(n + 2)
            gens = [C(n, k) for k in range(n)] + [M0(n)] + ([swap(n)] if with_swap else [])
            what = "<C_k, M0, tau>" if with_swap else "<C_k, M0>"
            check(f"G  n={n} mod {m}: image of {what} has order {order}", order_found(gens, m, order), order)


if __name__ == "__main__":
    for section in (section_A, section_B, section_C, section_D, section_E, section_F, section_G):
        section()
    print(f"{CHECKS} checks, {FAILS} failures")
    sys.exit(1 if FAILS else 0)
