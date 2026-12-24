#!/usr/bin/env python3
"""Exact finite checks for the note cross-product-functional-completeness.md.

The five value operators XOR, AND, CROSS, COND, EQ act on A = F_2^3, written as the
integers 0..7 with x = x1 + 2*x2 + 4*x3.  The note determines which functions A^n -> A
are expression trees over which operators and literals, and extends the result to the
cross product over every finite field and to all finite simple rings.  Each line names
the statement of the note it tests:

  Book     the evaluator of section 38.45.2 on the words displayed in the section
  Thm 1    term functions without literals, normal form, counts, subalgebras
  Thm 2    counts with some literals
  Thm 3    explicit terms over XOR, CROSS and literals
  Thm 4    the 32 operator sets with all literals
  Thm 5    which literal sets suffice
  Thm 6    the 32 operator sets without literals
  Prop 7   the functions of XOR, CROSS, EQ without literals
  Thm 8    variables with values 0..15
  Thm 9    finite rings: all products on groups of order 2, 3, 4 (elementary) and 5
  Thm 10   the cross product over F_q, its generators and automorphisms

A function on a list of P points is stored as three P-bit integers, one per coordinate.
Families closed under XOR are F_2-vector spaces and are measured by their dimension.
CROSS and AND are bilinear, so closing a basis under them is exhaustive.  EQ is not;
there the program samples with a fixed seed, which can only give a lower bound for the
dimension.  The upper bounds are the proofs of the note.

Standard library only, no input files.  Exit status 1 if any check fails.
"""
from itertools import combinations, combinations_with_replacement, permutations, product
import random
import sys

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print(f"ok   {claim}")
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}")
    sys.stdout.flush()


# ------------------------------------------------------------------- operators

A = range(8)
E = (1, 2, 4)


def bit(x, i):
    return x >> i & 1


def XOR(x, y):
    return x ^ y


def AND(x, y):
    return x & y


def CROSS(x, y):
    r = 0
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        r |= (bit(x, j) & bit(y, k) ^ bit(x, k) & bit(y, j)) << i
    return r


def COND(x, y, z):
    return x & y | (x ^ 7) & z


def EQ(x, y):
    return 7 if x == y else 0


OPS = {"XOR": (XOR, 2), "AND": (AND, 2), "CROSS": (CROSS, 2), "COND": (COND, 3), "EQ": (EQ, 2)}
NAMES = tuple(OPS)
SETS = [frozenset(c) for r in range(6) for c in combinations(NAMES, r)]
S3 = list(permutations(range(3)))


def act(s, x):
    return sum(bit(x, i) << s[i] for i in range(3))


D = frozenset((0, 7))
B = [frozenset((0, e, 7 ^ e, 7)) for e in E]


# -------------------------------------------------- the one-word evaluator (book)

class EvalError(Exception):
    pass


def apply_value(op, arg):
    """arg(k) evaluates operand slot k = 0, 1, 2 on demand, in the order X, Y, Z."""
    x = arg(0)
    if op == 8:
        return x & 7
    if op == 12:
        y = arg(1)
        return COND(x & 7, y & 7, arg(2) & 7)
    z = arg(2)
    if op == 13:
        return EQ(x, z)
    return {9: XOR, 10: AND, 11: CROSS}[op](x & 7, z & 7)


def eval_leaf(code, env):
    return code if code < 8 else env[code - 8] if code < 11 else code & 7


def eval_sub(s, env):
    op = s & 15
    if op < 8:
        return op
    if op == 14:
        return env[0]
    if op == 15:
        raise EvalError
    return apply_value(op, lambda k: eval_leaf(s >> 4 + 4 * k & 15, env))


def eval_word(w):
    env = tuple(w >> 52 + 4 * k & 15 for k in range(3))
    sub = [w >> 4 + 16 * k & 0xFFFF for k in range(3)]
    op = w & 15
    if op < 8:
        return op
    if op == 14:
        x = eval_sub(sub[0], env)
        y = eval_sub(sub[1], (x,) + env[1:])
        return eval_sub(sub[2], (x, y, env[2]))
    if op == 15:
        code = eval_sub(sub[1], env)
        if code not in (0, 1, 2, 3, 5):
            raise EvalError
        x, z = eval_sub(sub[0], env), eval_sub(sub[2], env)
        return apply_value(code | 8, lambda k: x if k == 0 else z)
    return apply_value(op, lambda k: eval_sub(sub[k], env))


def run_word(w):
    try:
        return eval_word(w)
    except EvalError:
        return "error"


WORDS = {0x000307A201B2059C: 4, 0x000000220190001F: 4, 0x000000210090001F: 3,
         0x00000020000101BB: 0, 0x000201B00000001B: 2, 0x000298C1089201BE: 6,
         0x0080000000E0000F: "error", 0x0000000000F0000F: "error", 0x0000000000F00001: 1,
         0xBA9000200880001F: 3, 0xBA9000200980001F: 0, 0xBA9000200A80001F: 4,
         0x008000E000E000EE: 8, 0x008000E000E000FE: "error"}
check("Book: the operators as defined here give the values of all 14 words displayed in 38.45.3",
      {w: run_word(w) for w in WORDS}, WORDS)


# -------------------------------------------------------------------- Theorem 1

check("Thm 1: the five operators commute with the 6 permutations of the coordinates",
      all(f(*(act(s, x) for x in xs)) == act(s, f(*xs))
          for f, r in OPS.values() for xs in product(A, repeat=r) for s in S3))
check("Thm 1(a): COND(EQ(x,y),z,x) is z if x = y and x otherwise, on all 512 triples",
      all(COND(EQ(x, y), z, x) == (z if x == y else x) for x, y, z in product(A, repeat=3)))


def closure(gens, names=NAMES):
    """The least subset of A that contains gens and is closed under the operators."""
    S = set(gens)
    while True:
        new = {OPS[m][0](*xs) for m in names for xs in product(S, repeat=OPS[m][1])} - S
        if not new:
            return frozenset(S)
        S |= new


GEN = {C: closure(C) for r in range(1, 9) for C in map(frozenset, combinations(A, r))}
SUBS = {C for C in GEN if GEN[C] == C}
check("Thm 1(e): among the 255 nonempty subsets exactly {0,7}, B1, B2, B3 and A are subalgebras",
      SUBS, {D, *B, frozenset(A)})

isos = extend = 0
for S, T in product(SUBS, repeat=2):
    if len(S) != len(T):
        continue
    for image in permutations(sorted(T)):
        h = dict(zip(sorted(S), image))
        if all(h[OPS[m][0](x, y)] == OPS[m][0](h[x], h[y])
               for m in ("XOR", "AND", "CROSS", "EQ") for x, y in product(S, repeat=2)):
            isos += 1
            extend += any(all(act(s, x) == h[x] for x in S) for s in S3)
check("Thm 1: there are 16 isomorphisms between subalgebras, all induced by coordinate permutations",
      (isos, extend), (16, 16))


def stabilizer(xs, group=S3):
    return [s for s in group if all(act(s, x) == x for x in xs)]


def fixed(group):
    return frozenset(b for b in A if all(act(s, b) == b for s in group))


def log2_count(n, group):
    """log2 of the number of functions A^n -> A commuting with the group, by orbits."""
    seen, total, orbits, generated = set(), 0, 0, True
    for xs in product(A, repeat=n):
        if xs in seen:
            continue
        seen.update(tuple(act(s, x) for x in xs) for s in group)
        orbits += 1
        F = fixed(stabilizer(xs, group))
        total += {2: 1, 4: 2, 8: 3}[len(F)]
        if len(group) == 6:
            generated &= GEN[frozenset(xs)] == F
    return total, orbits, generated


for n, e, orbits in ((1, 6, 4), (2, 40, 20), (3, 288, 120), (4, 2176, 816)):
    N = 2 ** n
    check(f"Thm 1(c),(d), n={n}: on each of the {orbits} orbits of A^{n} the entries of a point generate the fixed"
          f" set of its stabiliser; the product of the orders is 2^{e} = 2^(N^2(N+1)/2)",
          (log2_count(n, S3), N * N * (N + 1) // 2), ((e, orbits, True), e))


# Functions of one variable, packed in 24 bits: 8 bits for each coordinate.

def pack8(vals):
    return sum(bit(v, i) << 8 * i + p for p, v in enumerate(vals) for i in range(3))


def cross8(f, g):
    f, g = [f >> 8 * i & 255 for i in range(3)], [g >> 8 * i & 255 for i in range(3)]
    return sum((f[(i + 1) % 3] & g[(i + 2) % 3] ^ f[(i + 2) % 3] & g[(i + 1) % 3]) << 8 * i for i in range(3))


def eq8(f, g):
    d = f ^ g
    return 0x010101 * (255 & ~(d | d >> 8 | d >> 16))


def unary_clone(names):
    """All functions of one variable over the operators, no literals: exhaustive."""
    S = {pack8(A)}
    while True:
        new = set()
        if "XOR" in names:
            new |= {f ^ g for f in S for g in S}
        if "AND" in names:
            new |= {f & g for f in S for g in S}
        if "CROSS" in names:
            new |= {cross8(f, g) for f in S for g in S}
        if "EQ" in names:
            new |= {eq8(f, g) for f in S for g in S}
        if "COND" in names:
            for f in S:
                new |= {a | b for a in {f & g for g in S} for b in {~f & g for g in S}}
        if new <= S:
            return S
        S |= new


CLONES = {M: unary_clone(M) for M in SETS}
equivariant = set()
for v in product(A, repeat=4):
    f = {}
    for a, value in zip((0, 7, 1, 6), v):
        for s in S3:
            f.setdefault(act(s, a), set()).add(act(s, value))
    if all(len(c) == 1 for c in f.values()):
        equivariant.add(pack8([min(f[x]) for x in A]))
check("Thm 1(b), n=1: closing the identity under the five operators gives exactly the 64 functions that commute with S3",
      (len(CLONES[frozenset(NAMES)]), CLONES[frozenset(NAMES)] == equivariant), (64, True))


# The normal form f = sum of L_u and M_{v,w}.

def Q(y):
    return XOR(XOR(AND(XOR(y, 7), EQ(CROSS(y, 7), y)), EQ(y, 0)), EQ(y, 7))


def L(u, x):
    r = 7
    for a, c in zip(x, u):
        r = AND(r, XOR(a, 0 if c else 7))
    return r


def M_term(v, w, x):
    return Q(L(v, x)) if v == w else CROSS(L(v, x), L(w, x))


def columns(x):
    return [tuple(bit(a, i) for a in x) for i in range(3)]


check("Thm 1, proof: bit i of Q(y) is the product of the two other bits of y",
      all(bit(Q(y), i) == bit(y, (i + 1) % 3) & bit(y, (i + 2) % 3) for y in A for i in range(3)))
rng = random.Random(45)
for n in (1, 2, 3):
    U = list(product((0, 1), repeat=n))
    keys = [(u, v, w) for u in U for v, w in combinations_with_replacement(U, 2)]
    good = True
    for x in product(A, repeat=n):
        c = columns(x)
        for u, v, w in keys:
            want = sum((c[i] == u and sorted((c[(i + 1) % 3], c[(i + 2) % 3])) == [v, w]) << i for i in range(3))
            good &= AND(L(u, x), M_term(v, w, x)) == want
    check(f"Thm 1, proof, n={n}: each of the {len(keys)} terms L_u AND M_vw marks the places i with"
          " c_i = u and {c_j,c_k} = {v,w}", (good, len(keys)), (True, 2 ** (2 * n - 1) * (2 ** n + 1)))


def random_equivariant(n):
    f = {}
    for xs in product(A, repeat=n):
        if xs not in f:
            value = rng.choice(sorted(fixed(stabilizer(xs))))
            for s in S3:
                f[tuple(act(s, x) for x in xs)] = act(s, value)
    return f


good = True
for n, trials in ((1, 40), (2, 10)):
    U = list(product((0, 1), repeat=n))
    for _ in range(trials):
        f = random_equivariant(n)
        g = {}
        for x in f:
            c = columns(x)
            for i in range(3):
                key = (c[i], *sorted((c[(i + 1) % 3], c[(i + 2) % 3])))
                good &= g.setdefault(key, bit(f[x], i)) == bit(f[x], i)
        for x in f:
            total = 0
            for (u, v, w), value in g.items():
                if value:
                    total = XOR(total, AND(L(u, x), M_term(v, w, x)))
            good &= total == f[x]
check("Thm 1, proof: formula (4) reproduces 40 random equivariant functions of one and 10 of two variables", good)


# ------------------------------------------- spans of functions on a list of points

def span(points, gens, ops, target=None, seed=1, trials=400, raw=()):
    """Dimension of the least XOR-closed family that contains gens (lists of values in A)
    and is closed under ops.  With EQ the result is a lower bound.  raw: extra lists that
    EQ may compare with members of the family (variables that hold four bits)."""
    P = len(points)
    full = (1 << P) - 1
    basis, members = {}, []

    def add(f):
        w = f[0] | f[1] << P | f[2] << 2 * P
        while w:
            top = w.bit_length()
            if top not in basis:
                basis[top] = w
                members.append(f)
                return
            w ^= basis[top]

    for g in gens:
        add(tuple(sum(bit(v, i) << p for p, v in enumerate(g)) for i in range(3)))
    for g in raw:
        z = sum((v < 8) << p for p, v in enumerate(g))
        add((z, z, z))
    if "EQ" in ops:
        add((full, full, full))
    r = random.Random(seed)
    done = 0
    while True:
        while done < len(members) and len(members) != target:
            f = members[done]
            for g in members[:done + 1]:
                if "CROSS" in ops:
                    add(tuple(f[(i + 1) % 3] & g[(i + 2) % 3] ^ f[(i + 2) % 3] & g[(i + 1) % 3] for i in range(3)))
                if "AND" in ops:
                    add(tuple(a & b for a, b in zip(f, g)))
            done += 1
        size = len(members)
        if "EQ" in ops and size != target:
            for _ in range(trials):
                a = b = c = 0
                for f in members:
                    if r.random() < 0.5:
                        a, b, c = a ^ f[0], b ^ f[1], c ^ f[2]
                z = full & ~(a | b | c)
                add((z, z, z))
                if len(members) == target:
                    break
        if len(members) in (size, target):
            return len(members)


def setup(n, literals=(), domain=A):
    pts = list(product(domain, repeat=n))
    return pts, [[p[i] & 7 for p in pts] for i in range(n)] + [[c] * len(pts) for c in literals]


# -------------------------------------------------------------------- Theorem 2

kinds = {}
for C in GEN:
    G = stabilizer(C)
    kinds.setdefault(len(G), set()).add("D" if C <= D else "B" if any(C <= b for b in B) else "other")
check("Thm 2: the pointwise stabiliser of a literal set has order 6 inside {0,7}, order 2 inside some B_i"
      " but not inside {0,7}, order 1 otherwise (255 sets)", kinds, {6: {"D"}, 2: {"B"}, 1: {"other"}})
check("Thm 2: the functions that commute with one transposition number 2^(N^3+N^2(N+1)/2) for n=1,2,3",
      [log2_count(n, stabilizer((1,)))[0] for n in (1, 2, 3)],
      [N ** 3 + N * N * (N + 1) // 2 for N in (2, 4, 8)])
for n in (1, 2):
    N = 2 ** n
    small, middle, all_ = N * N * (N + 1) // 2, N ** 3 + N * N * (N + 1) // 2, 3 * N ** 3
    for C, e in (((), small), ((0,), small), ((1,), middle), ((1, 6, 7), middle), ((1, 2), all_), ((5, 6), all_)):
        check(f"Thm 2, n={n}: the five operators with the literals {{{','.join(map(str, C))}}} reach dimension {e}",
              span(*setup(n, C), {"AND", "CROSS", "EQ"}, target=e), e)


# -------------------------------------------------------------------- Theorem 3

def AND3(x, y):
    r = 0
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        r = XOR(r, CROSS(CROSS(E[k], CROSS(E[i], x)), CROSS(E[k], CROSS(E[j], y))))
    return r


def EQ3(x, z):
    u = XOR(XOR(x, z), 7)
    t = CROSS(CROSS(CROSS(2, CROSS(1, u)), CROSS(1, CROSS(2, u))), CROSS(4, CROSS(1, u)))
    return XOR(t, CROSS(t, 5))


check("Thm 3: e_k x (e_j x x) = x_k e_j for j != k",
      all(CROSS(E[k], CROSS(E[j], x)) == bit(x, k) * E[j] for x in A for j, k in permutations(range(3), 2)))
check("Thm 3: the terms (6), (7) and (8) in XOR, CROSS and literals agree with AND, EQ and COND everywhere",
      all(AND3(x, y) == x & y and EQ3(x, y) == EQ(x, y) for x, y in product(A, repeat=2))
      and all(XOR(AND3(x, XOR(y, z)), z) == COND(x, y, z) for x, y, z in product(A, repeat=3)))
good = True
AND3_T = [[AND3(x, y) for y in A] for x in A]
EQ3_T = [[EQ3(x, y) for y in A] for x in A]
for n, trials in ((1, 20), (2, 3)):
    pts = list(product(A, repeat=n))
    for _ in range(trials):
        f = {p: rng.randrange(8) for p in pts}
        for x in pts:
            total = 0
            for a in pts:
                term = f[a]
                for l in range(n):
                    term = AND3_T[term][EQ3_T[x[l]][a[l]]]
                total = XOR(total, term)
            good &= total == f[x]
check("Thm 3: formula (9) reproduces 20 random functions of one variable and 3 of two variables", good)
for n in (1, 2):
    for C in ((1, 2), (5, 6)):
        check(f"Thm 3 and 5, n={n}: XOR and CROSS with only the literals {C[0]},{C[1]} give dimension {3 * 8 ** n},"
              " that is, every function", span(*setup(n, C), {"CROSS"}), 3 * 8 ** n)


# -------------------------------------------------------------------- Theorem 4

def preserving(R):
    width = len(next(iter(R)))
    return frozenset(m for m, (f, r) in OPS.items()
                     if all(tuple(f(*(t[i] for t in ts)) for i in range(width)) in R for ts in product(R, repeat=r)))


PAIRS = list(product(A, repeat=2))
K_REL = {(x, y) for x, y in PAIRS if x & 1 == y & 1}
S_REL = {(x, y) for x, y in PAIRS if x == y or x == 0 or y == 0}
E_REL = {(x, y) for x, y in PAIRS if x ^ y in D}
P_K, P_S, P_E = map(preserving, (K_REL, S_REL, E_REL))
check("Thm 4: K (equal first bits) is preserved exactly by XOR, AND, COND; S (x=y or x=0 or y=0) exactly by AND,"
      " CROSS, EQ; E (congruence modulo {0,7}) exactly by XOR, EQ",
      (P_K, P_S, P_E), (frozenset(("XOR", "AND", "COND")), frozenset(("AND", "CROSS", "EQ")), frozenset(("XOR", "EQ"))))
check("Thm 4: all three relations contain the diagonal, so literals preserve them, and each is violated by the function named in the proof",
      (all((x, x) in R for x in A for R in (K_REL, S_REL, E_REL)),
       (EQ(0, 0), EQ(2, 0)) in K_REL, (1, 2) in S_REL, (0 & 1, 7 & 1) in E_REL,
       (0, 2) in K_REL, (0, 1) in S_REL, (0, 7) in E_REL), (True, False, False, False, True, True, True))


def NOT(z):
    return COND(z, 0, 7)


def cross_by_bits(land, lxor):
    """CROSS from EQ, a bitwise AND, a bitwise XOR and literals."""
    def b(i, x):
        return EQ(land(x, E[i]), E[i])

    def f(x, z):
        r = 0
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            r = lxor(r, land(E[i], lxor(land(b(j, x), b(k, z)), land(b(k, x), b(j, z)))))
        return r
    return f


AND_C = lambda x, y: COND(x, y, 0)
XOR_C = lambda x, z: COND(x, NOT(z), z)
CR1, CR2 = cross_by_bits(AND, XOR), cross_by_bits(AND_C, XOR_C)
check("Thm 4, table: every replacement term agrees with the operator it replaces",
      all(AND_C(x, y) == x & y and XOR_C(x, y) == x ^ y and CR1(x, y) == CR2(x, y) == CROSS(x, y) for x, y in PAIRS)
      and all(XOR(AND(x, XOR(y, z)), z) == COND(x, y, z) for x, y, z in product(A, repeat=3)))
MINIMAL = [frozenset(s.split()) for s in ("XOR CROSS", "COND CROSS", "COND EQ", "XOR AND EQ")]
COMPLETE = [M for M in SETS if any(m <= M for m in MINIMAL)]
check("Thm 4: each of the 32 operator sets contains one of the 4 minimal sets (17 sets) or preserves K, S or E (15 sets), never both",
      (len(SETS), len(COMPLETE), all((M in COMPLETE) != any(M <= p for p in (P_K, P_S, P_E)) for M in SETS)),
      (32, 17, True))


# -------------------------------------------------------------------- Theorem 5

def distinct_columns(a, b):
    return len({(bit(a, i), bit(b, i)) for i in range(3)}) == 3


GOOD = [p for p in combinations(A, 2) if distinct_columns(*p)]
check("Thm 5: 12 of the 28 pairs of literals have three different columns", (len(GOOD), len(list(combinations(A, 2)))), (12, 28))
check("Thm 5: a literal set lies in no B_i exactly when it contains such a pair (255 sets)",
      all((not any(C <= b for b in B)) == any(distinct_columns(a, b) for a in C for b in C) for C in GEN))
good = True
for C in GEN:
    outside = not any(C <= b for b in B)
    for M in COMPLETE:
        G = closure(C, M)
        good &= G == frozenset(A) if outside else any(G <= b for b in B)
check("Thm 5: for each of the 17 complete operator sets and each of the 255 literal sets C, all eight literals"
      " are generated from C exactly when C lies in no B_i", good)


# -------------------------------------------------------- Theorem 6, Proposition 7

FULL = [M for M in SETS if {"CROSS", "EQ"} <= M and ("COND" in M or {"XOR", "AND"} <= M)]
ZERO = {(0,)}
PHI = {(0, 0), (7, 7), (1, 6), (6, 1)}
AFF = {t for t in product((0, 7), repeat=4) if t[0] ^ t[1] ^ t[2] ^ t[3] == 0}
OBST = [preserving(R) for R in (ZERO, PHI, S_REL, AFF)]
check("Thm 6: {0} is preserved by all operators but EQ, the exchange of 1 and 6 on B1 by all but CROSS,"
      " S by AND, CROSS, EQ, and the affine relation on {0,7} by XOR, CROSS, EQ",
      [set(NAMES) - p for p in OBST], [{"EQ"}, {"CROSS"}, {"XOR", "COND"}, {"AND", "COND"}])
check("Thm 6: 5 operator sets pass all four obstructions; the least ones are {COND,CROSS,EQ} and {XOR,AND,CROSS,EQ}",
      (all((M in FULL) != any(M <= p for p in OBST) for M in SETS), len(FULL),
       {M for M in FULL if not any(X < M for X in FULL)}),
      (True, 5, {frozenset(("COND", "CROSS", "EQ")), frozenset(("XOR", "AND", "CROSS", "EQ"))}))
check("Thm 6: 0, 7, XOR, AND from COND, CROSS, EQ without literals",
      all(CROSS(x, x) == 0 and EQ(x, x) == 7 and COND(x, y, CROSS(x, x)) == x & y
          and COND(x, COND(y, CROSS(x, x), EQ(x, x)), y) == x ^ y for x, y in PAIRS))
check("Thm 6, n=1: by exhaustive closure for all 32 operator sets, exactly these 5 sets and {XOR,CROSS,EQ} give all 64 term functions",
      {M for M in SETS if len(CLONES[M]) == 64}, set(FULL) | {frozenset(("XOR", "CROSS", "EQ"))})


def par(z):
    return bin(z).count("1") & 1


check("Prop 7, proof: z x 7 = z + 7|z|, and e(z) = (z x 7) + 7 equals e_i on e_i and e_i+7",
      all(CROSS(z, 7) == z ^ 7 * par(z) for z in A) and all(XOR(CROSS(z, 7), 7) == e for e in E for z in (e, e ^ 7)))
good = True
for x, y in product(A, repeat=2):
    sep = [(EQ(v, 0), EQ(v, 7), 7 * par(v)) for v in (x, y)] + [EQ(XOR(CROSS(x, 7), 7), XOR(CROSS(y, 7), 7))]
    for x2, y2 in product(A, repeat=2):
        sep2 = [(EQ(v, 0), EQ(v, 7), 7 * par(v)) for v in (x2, y2)] + [EQ(XOR(CROSS(x2, 7), 7), XOR(CROSS(y2, 7), 7))]
        good &= (sep == sep2) == any((act(s, x), act(s, y)) == (x2, y2) for s in S3)
check("Prop 7, proof, n=2: the invariants [x=0], [x=7], |x|, [e(x)=e(y)] separate the 20 orbits", good)
for n, trials in ((1, 400), (2, 400), (3, 1500)):
    N = 2 ** n
    e = N * N * (N + 1) // 2 - (N - n - 1)
    check(f"Prop 7, n={n}: XOR, CROSS, EQ without literals reach dimension {e}, which is {N - n - 1} less than with AND",
          span(*setup(n), {"CROSS", "EQ"}, trials=trials, target=e if n == 3 else None), e)
    check(f"Thm 6, n={n}: XOR, AND, CROSS, EQ without literals reach dimension {N * N * (N + 1) // 2}",
          span(*setup(n), {"CROSS", "EQ", "AND"}, trials=trials, target=N * N * (N + 1) // 2), N * N * (N + 1) // 2)


# -------------------------------------------------------------------- Theorem 8

V = range(16)
check("Thm 8: r = XOR(x,0) = COND(0,0,x) reads the low three bits, d = EQ(x,r) tells x < 8, and (r,d) determines x",
      (all(COND(0, 0, x & 7) == XOR(x & 7, 0) == x & 7 and EQ(x, x & 7) == 7 * (x < 8) for x in V),
       len({(x & 7, EQ(x, x & 7)) for x in V})), (True, 16))
pts, gens = setup(1, A, V)
check("Thm 8, n=1: XOR, CROSS, AND, COND without EQ give dimension 24, the functions of the low three bits",
      span(pts, gens, {"CROSS", "AND"}), 24)
for name, ops in (("XOR, CROSS, EQ", {"CROSS", "EQ"}), ("XOR, AND, EQ", {"AND", "EQ"})):
    check(f"Thm 8, n=1: {name} with all literals reach dimension 48, every function from 0..15 to 0..7",
          span(pts, gens, ops, target=48, raw=[list(V)]), 48)
pts, gens = setup(1, (1, 2), V)
check("Thm 8, n=1: XOR, CROSS, EQ with the literals 1, 2 reach dimension 48",
      span(pts, gens, {"CROSS", "EQ"}, target=48, raw=[list(V)]), 48)
tau = stabilizer((1,))
bound = sum({4: 2, 8: 3}[len(fixed(stabilizer((x & 7,), tau)))] / len({act(s, x & 7) for s in tau}) for x in V)
pts, gens = setup(1, (1, 7), V)
check("Thm 8, n=1: with the literals 1, 7 of B1 all operators reach dimension 28, the bound given by the exchange of bits 2 and 3",
      (span(pts, gens, {"CROSS", "AND", "EQ"}, raw=[list(V)]), bound), (28, 28))
pts, gens = setup(2, (1, 2), V)
check("Thm 8, n=2: XOR, CROSS, EQ with the literals 1, 2 reach dimension 768, every function of two such variables",
      span(pts, gens, {"CROSS", "EQ"}, target=768, raw=[[p[i] for p in pts] for i in (0, 1)]), 768)


# -------------------------------------------------------------------- Theorem 9

class Echelon:
    """Row echelon form over F_p, vectors as lists of residues."""

    def __init__(self, p):
        self.p, self.rows = p, {}

    def insert(self, v):
        p = self.p
        if p == 2:
            w = int("".join(map(str, v)), 2)
            while w:
                top = w.bit_length()
                if top not in self.rows:
                    self.rows[top] = w
                    return True
                w ^= self.rows[top]
            return False
        v = list(v)
        for i in range(len(v)):
            if v[i]:
                if i not in self.rows:
                    c = pow(v[i], -1, p)
                    self.rows[i] = [c * a % p for a in v]
                    return True
                c, row = v[i], self.rows[i]
                v = [(a - c * b) % p for a, b in zip(v, row)]
        return False


def generated_dimension(p, digits, mul, functions, full):
    """Dimension over F_p of the ring of functions generated by the given ones (tuples of element indices)."""
    ech, pool = Echelon(p), []

    def add(f):
        if ech.insert([d for v in f for d in digits[v]]):
            pool.append(f)

    for f in functions:
        add(f)
    i = 0
    while i < len(pool) < full:
        for g in pool[:i + 1]:
            f = pool[i]
            add(tuple(mul[a][b] for a, b in zip(f, g)))
            add(tuple(mul[b][a] for a, b in zip(f, g)))
        i += 1
    return len(pool)


def ring_survey(p, d, arities):
    """All biadditive products on (Z/p)^d: is 'all functions of n variables' the same as 'simple, R*R != 0'?"""
    elements = list(product(range(p), repeat=d))
    index = {x: i for i, x in enumerate(elements)}
    order = len(elements)
    plus = [[index[tuple((a + b) % p for a, b in zip(x, y))] for y in elements] for x in elements]
    mismatch, simple_rings = {n: [] for n in arities}, []
    for sc in product(range(p), repeat=d ** 3):
        mul = [[index[tuple(sum(sc[(i * d + j) * d + k] * x[i] * y[j] for i in range(d) for j in range(d)) % p
                            for k in range(d))] for y in elements] for x in elements]
        simple = True
        for g in range(1, order):
            ideal = {0, g}
            while True:
                more = {plus[a][b] for a in ideal for b in ideal} | {mul[a][r] for a in ideal for r in range(order)} \
                    | {mul[r][a] for a in ideal for r in range(order)}
                if more <= ideal:
                    break
                ideal |= more
            simple &= len(ideal) == order
        target = simple and any(map(any, mul))
        if target:
            simple_rings.append(mul)
        for n in arities:
            pts = list(product(range(order), repeat=n))
            gens = [tuple(x[i] for x in pts) for i in range(n)] + [(c,) * len(pts) for c in range(order)]
            if (generated_dimension(p, elements, mul, gens, d * len(pts)) == d * len(pts)) != target:
                mismatch[n].append((simple, any(map(any, mul))))
    return mismatch, simple_rings, elements, plus


for p, d, products_, simple_count in ((2, 1, 2, 1), (3, 1, 3, 2), (5, 1, 5, 4), (2, 2, 256, 171)):
    mismatch, rings, elements, plus = ring_survey(p, d, (1, 2))
    name = f"(Z/{p})^{d}" if d > 1 else f"Z/{p}"
    check(f"Thm 9: on {name}, {simple_count} of the {products_} biadditive products are simple with R*R != 0",
          len(rings), simple_count)
    expected = {1: [(True, False)] if p == 2 and d == 1 else [], 2: []}
    check(f"Thm 9: for each of these {products_} products on {name}, constants, + and the product give all functions of"
          " 2 variables exactly when the ring is simple with R*R != 0; for 1 variable "
          + ("the zero ring is the only exception" if p == 2 and d == 1 else "the same holds"),
          mismatch, expected)
    if d == 2:
        good, tested = True, 0
        for mul in rings:
            for r in range(len(elements) + 1):
                for C in combinations(range(len(elements)), r):
                    sub = {0, *C}
                    while True:
                        more = {plus[a][b] for a in sub for b in sub} | {mul[a][b] for a in sub for b in sub}
                        if more <= sub:
                            break
                        sub |= more
                    size = generated_dimension(p, elements, mul, [tuple(range(4))] + [(c,) * 4 for c in C], 8)
                    good &= (size == 8) == (len(sub) == 4)
                    tested += 1
        check(f"Thm 9: for these {len(rings)} simple rings and all 16 sets C of constants, all functions of one variable"
              " arise from C exactly when C generates the ring", (good, tested), (True, 16 * len(rings)))


# ------------------------------------------------------------------- Theorem 10

class Field:
    """F_q with elements 0..q-1, digits in base p; multiplication modulo the first irreducible polynomial found."""

    def __init__(self, p, k):
        self.p, self.k, self.q = p, k, p ** k
        q = self.q
        self.dig = [[a // p ** i % p for i in range(k)] for a in range(q)]

        def undig(d):
            return sum(c * p ** i for i, c in enumerate(d))

        self.add = [[undig([(x + y) % p for x, y in zip(self.dig[a], self.dig[b])]) for b in range(q)] for a in range(q)]
        self.neg = [undig([-x % p for x in self.dig[a]]) for a in range(q)]
        for low in product(range(p), repeat=k):
            mul = [[0] * q for _ in range(q)]
            for a, b in product(range(q), repeat=2):
                r = [0] * (2 * k - 1)
                for i, x in enumerate(self.dig[a]):
                    for j, y in enumerate(self.dig[b]):
                        r[i + j] = (r[i + j] + x * y) % p
                for i in range(2 * k - 2, k - 1, -1):
                    c, r[i] = r[i], 0
                    for j in range(k):
                        r[i - k + j] = (r[i - k + j] - c * low[j]) % p
                mul[a][b] = undig(r[:k])
            if all(mul[a][b] for a in range(1, q) for b in range(1, q)):
                break
        self.mul = mul
        for g in range(1, q):
            x, order = g, 1
            while x != 1:
                x, order = mul[x][g], order + 1
            if order == q - 1:
                self.gen = g
                break

    def vadd(self, x, y):
        return tuple(self.add[a][b] for a, b in zip(x, y))

    def cross(self, x, y):
        mul, add, neg = self.mul, self.add, self.neg
        return (add[mul[x[1]][y[2]]][neg[mul[x[2]][y[1]]]],
                add[mul[x[2]][y[0]]][neg[mul[x[0]][y[2]]]],
                add[mul[x[0]][y[1]]][neg[mul[x[1]][y[0]]]])

    def dot(self, x, y):
        r = 0
        for a, b in zip(x, y):
            r = self.add[r][self.mul[a][b]]
        return r

    def digits(self, x):
        return [d for a in x for d in self.dig[a]]

    def subring_basis(self, gens):
        """An F_p-basis of the subring generated by gens, with the words that give it."""
        ech, basis, words = Echelon(self.p), [], []
        for t, g in enumerate(gens):
            if ech.insert(self.digits(g)):
                basis.append(g)
                words.append((t,))
        i = 0
        while i < len(basis) < 3 * self.k:
            for j in range(i):
                c = self.cross(basis[i], basis[j])
                if ech.insert(self.digits(c)):
                    basis.append(c)
                    words.append((i, j))
            i += 1
        return basis, words


FIELDS = {p ** k: Field(p, k) for p, k in ((2, 1), (3, 1), (2, 2), (5, 1), (7, 1), (2, 3), (3, 2), (11, 1), (13, 1), (2, 4))}
E1, E2 = (1, 0, 0), (0, 1, 0)
check("Thm 10(b): e_1 and l*e_2, l a generator of the multiplicative group, generate F_q^3 as a ring for q = "
      + ", ".join(map(str, FIELDS)),
      all(len(F.subring_basis([E1, (0, F.gen, 0)])[0]) == 3 * F.k for F in FIELDS.values()))
check("Thm 10(b): v x v = 0, so one element generates at most p elements, for q <= 16",
      all(F.cross(v, v) == (0, 0, 0) for F in FIELDS.values() for v in product(range(F.q), repeat=3)))
check("Thm 10(c),(e): exactly q^2 vectors satisfy x.x = 0, for the same ten values of q",
      [sum(F.dot(v, v) == 0 for v in product(range(F.q), repeat=3)) for F in FIELDS.values()], [q * q for q in FIELDS])
for p, count in ((2, 24), (3, 432), (5, 12000)):
    F = FIELDS[p]
    vectors = list(product(range(p), repeat=3))
    generate = 0
    good = True
    for a in vectors:
        for b in vectors:
            c = F.cross(a, b)
            whole = len(F.subring_basis([a, b])[0]) == 3
            generate += whole
            good &= whole == (F.dot(c, c) != 0)
    check(f"Thm 10(c), p={p}: a, b generate F_p^3 exactly when (a x b).(a x b) != 0; this holds for {count}"
          f" = (p^3-p^2)(p^3-p) of the {p ** 6} ordered pairs", (good, generate, (p ** 3 - p * p) * (p ** 3 - p)), (True, count, count))
check("Thm 10(c), p=2: these are the pairs with three different columns of Thm 5",
      all((F2.dot(c, c) != 0) == distinct_columns(sum(t << i for i, t in enumerate(a)), sum(t << i for i, t in enumerate(b)))
          for F2 in (FIELDS[2],) for a in product((0, 1), repeat=3) for b in product((0, 1), repeat=3)
          for c in (F2.cross(a, b),)))


def ring_automorphisms(F):
    """All pairs (image of e_1, image of l*e_2) that extend to an automorphism of (F_q^3, +, x), additive maps included."""
    q, p = F.q, F.p
    vectors = list(product(range(q), repeat=3))
    index = {v: i for i, v in enumerate(vectors)}
    cross = [[index[F.cross(x, y)] for y in vectors] for x in vectors]
    plus = [[index[F.vadd(x, y)] for y in vectors] for x in vectors]
    basis, words = F.subring_basis([E1, (0, F.gen, 0)])
    coords = {}
    for c in product(range(p), repeat=len(basis)):
        s = 0
        for m, b in zip(c, basis):
            for _ in range(m):
                s = plus[s][index[b]]
        coords[s] = [(t, m) for t, m in enumerate(c) if m]
    relations = [(i, j, coords[index[F.cross(basis[i], basis[j])]])
                 for i in range(len(basis)) for j in range(i) if (i, j) not in words]
    relations.sort(key=lambda r: r[0] + r[1])
    found = set()
    for x in range(q ** 3):
        for y in range(q ** 3):
            image = [x, y]
            for i, j in words[2:]:
                image.append(cross[image[i]][image[j]])
            for i, j, c in relations:
                s = 0
                for t, m in c:
                    for _ in range(m):
                        s = plus[s][image[t]]
                if s != cross[image[i]][image[j]]:
                    break
            else:
                if any(image):              # a nonzero homomorphism of a simple ring is injective
                    found.add((vectors[x], vectors[y]))
    return found


def special_orthogonal(F):
    unit = [v for v in product(range(F.q), repeat=3) if F.dot(v, v) == 1]
    return [(x, y, F.cross(x, y)) for x in unit for y in unit if F.dot(x, y) == 0]


for q in (2, 3, 4, 5, 7, 8, 9):
    F = FIELDS[q]
    SO3 = special_orthogonal(F)
    predicted, power = set(), F.gen
    for _ in range(F.k):
        predicted |= {(g[0], tuple(F.mul[power][t] for t in g[1])) for g in SO3}
        x = power
        for _ in range(F.p - 1):
            x = F.mul[x][power]
        power = x
    found = ring_automorphisms(F)
    check(f"Thm 10(d), q={q}: a search over the images of the two generators finds {F.k * q * (q * q - 1)} ring automorphisms,"
          f" exactly the products of SO_3 (order {q * (q * q - 1)}) and the Galois group (order {F.k})",
          (len(SO3), len(found), found == predicted), (q * (q * q - 1), F.k * q * (q * q - 1), True))
good = True
for q in (2, 3, 4, 5, 7):
    F = FIELDS[q]
    vectors = list(product(range(q), repeat=3))
    probe = vectors if q <= 5 else [E1, E2, (0, 0, 1)]
    for x in vectors:
        good &= (F.dot(x, x) == 0) == all(F.cross(x, F.cross(x, F.cross(x, y))) == (0, 0, 0) for y in probe)
check("Thm 10(e): x.x = 0 exactly when x x (x x (x x y)) = 0 for all y, for q = 2, 3, 4, 5, 7", good)
maps8 = 0
for v in product((0, 1), repeat=8):
    f = [x * t for x, t in zip(A, v)]
    if v[0] == 0 and all(f[act(s, x)] == act(s, f[x]) for x in A for s in S3):
        maps8 += 1
check("Thm 10(e), q=2: XOR and CROSS without literals give 2 functions of one variable, but 8 commute with S3 and send each x to 0 or x",
      (2 ** span(*setup(1), {"CROSS"}), maps8), (2, 8))
check("Thm 10(e), q=2: XOR and CROSS without literals give 2^17 functions of two variables", span(*setup(2), {"CROSS"}), 17)
for q in (3, 4):
    F = FIELDS[q]
    vectors = list(product(range(q), repeat=3))
    index = {v: i for i, v in enumerate(vectors)}
    mul = [[index[F.cross(x, y)] for y in vectors] for x in vectors]
    digits = [F.digits(v) for v in vectors]
    full = 3 * F.k * q ** 3
    gens = [tuple(range(q ** 3)), (index[E1],) * q ** 3, (index[(0, F.gen, 0)],) * q ** 3]
    check(f"Thm 10(a),(b), q={q}: x, e_1 and l*e_2 span dimension {full} over F_{F.p}, every function from F_{q}^3 to itself",
          generated_dimension(F.p, digits, mul, gens, full), full)

good, separated = True, 0
for q in (2, 3):
    F = FIELDS[q]
    vectors = list(product(range(q), repeat=3))
    index = {v: i for i, v in enumerate(vectors)}
    mul = [[index[F.cross(x, y)] for y in vectors] for x in vectors]
    for _ in range(150):
        size, number = rng.randrange(1, 7), rng.randrange(1, 3)
        fs = [tuple(rng.choice((0, 1, rng.randrange(q ** 3))) for _ in range(size)) for _ in range(number)]
        separates = len(set(zip(*fs))) == size
        separated += separates
        dim = generated_dimension(q, vectors, mul, fs + [(c,) * size for c in range(q ** 3)], 3 * size)
        good &= (dim == 3 * size) == separates
check("Thm 9(iii): for F_2^3 and F_3^3, 300 random sets of functions on at most 6 points give with the constants every"
      " function exactly when they separate the points; both cases occur", (good, 50 < separated < 250), (True, True))

print(f"{CHECKS} checks, {FAILS} failures")
sys.exit(1 if FAILS else 0)
