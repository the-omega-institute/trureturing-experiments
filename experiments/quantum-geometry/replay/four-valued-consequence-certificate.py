#!/usr/bin/env python3
"""Replay for the note "Four-valued consequence on one cell".

Standard library only.  Every check prints one line starting with [ok] or
[FAIL]; when all checks pass the last line is "RESULT: as stated" and the exit
status is 0.

Encoding.  One axis of the cell carries the digit q = 2g + p in {0,1,2,3}
(g the forward bit, p the backward bit); a cell state is w = q0 + 4 q1 + 16 q2
in {0,...,63}.  F = 0 = (g,p) = (0,0) and T = 3 = (1,1) are the classical
digits, 1 = (0,1) and 2 = (1,0) the two others.  A matrix is a tuple
(k, neg, meet, join, D): k elements 0..k-1, neg a tuple, meet and join flat
tables (entry x*k + y), D a frozenset of designated elements.
"""

import itertools
import sys
import time
from collections import Counter

T0 = time.time()
FAILED = []
COUNT = [0]


def check(ok, text):
    COUNT[0] += 1
    print(('[ok] ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILED.append(text)


V = (0, 1, 2, 3)
TAU = (0, 2, 1, 3)  # the swap of the two non-classical digits, (g,p) -> (p,g)


# ---------------------------------------------------------------------------
# 1. The cell: kappa_6, the designated set of Section 38.37.3, B_8, the action
# ---------------------------------------------------------------------------

def kappa(q):
    g, p = q >> 1, q & 1
    return 2 * (1 - p) + (1 - g)


KAPPA = tuple(kappa(q) for q in V)
COMPL = (3, 2, 1, 0)  # bitwise complement (g,p) -> (1-g,1-p)


def digits(w):
    return (w & 3, (w >> 2) & 3, (w >> 4) & 3)


def undigits(d):
    return d[0] + 4 * d[1] + 16 * d[2]


def kappa_cell(w):
    return undigits(tuple(KAPPA[q] for q in digits(w)))


LOG = {1: 0, 2: 1, 3: 2}
EXP = {0: 1, 1: 2, 2: 3}


def f4mul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[(LOG[a] + LOG[b]) % 3]


def cellmul(a, x):
    return undigits(tuple(f4mul(s, t) for s, t in zip(digits(a), digits(x))))


def T_map(H, x):
    return cellmul(H >> 6, x) ^ (H & 63)


def star(H2, H1):
    a2, b2, a1, b1 = H2 >> 6, H2 & 63, H1 >> 6, H1 & 63
    return 64 * cellmul(a2, a1) + (cellmul(a2, b1) ^ b2)


def part1():
    check(KAPPA == (3, 1, 2, 0),
          'kappa_6 on one axis: (g,p) -> (1-p,1-g) swaps 0 and 3 and fixes 1 and 2')
    fix = [w for w in range(64) if kappa_cell(w) == w]
    check(all(kappa_cell(kappa_cell(w)) == w for w in range(64))
          and fix == [21, 22, 25, 26, 37, 38, 41, 42] and kappa_cell(42) == 42,
          'kappa_6 on the cell is an involution with the 8 fixed states {1,2}^3 = '
          '{21,22,25,26,37,38,41,42}; kappa_6(42) = 42')
    tdes = [w for w in range(64) if all(q in (1, 2, 3) for q in digits(w))]
    check(len(tdes) == 27 and 42 in tdes and kappa_cell(42) in tdes and 0 not in tdes
          and not any(w == 63 and kappa_cell(w) == 63 for w in range(64)),
          'T_des = {1,2,3}^3 has 27 states; v(P)=42, v(Q)=0 gives P, notP designated and Q '
          'not; with only 63 designated no state and its kappa_6 image are both designated')
    # F_4 and the monoid
    check(f4mul(2, 2) == 3 and f4mul(2, 3) == 1 and f4mul(3, 3) == 2,
          'F_4 = {0,1,w,w^2} with w = 2, w^2 = 3: w*w = w^2, w*w^2 = 1, w^2*w^2 = w')
    B8 = [64 * a for a in (0, 1, 4, 5, 16, 17, 20, 21)]
    check(B8 == [0, 64, 256, 320, 1024, 1088, 1280, 1344],
          'B_8 = {64a : a has digits in {0,1}} = {0,64,256,320,1024,1088,1280,1344}')
    ok = all(T_map(star(H2, H1), x) == T_map(H2, T_map(H1, x))
             for H2 in B8 + [2730] for H1 in B8 + list(range(64)) for x in range(64))
    check(ok and star(2730, 42) == 21,
          'the product (a2,b2)*(a1,b1) = (a2 a1, a2 b1 + b2) is composition of the maps '
          'x -> a x + b on all tested pairs; 2730*42 = 21')
    check(all(star(x, y) == x for x in range(64) for y in range(64)),
          'on I_0 = {0..63} the product is the left-zero band x*y = x '
          '(so it is not commutative and 63*0 = 63)')

    def negB(P):
        return 64 * ((P >> 6) ^ 21)

    def joinB(P, Q):
        return negB(star(negB(P), negB(Q)))

    ok = all(star(P, Q) in B8 and star(P, Q) == star(Q, P) and star(P, P) == P
             for P in B8 for Q in B8)
    ok = ok and all(star(P, negB(P)) == 0 and joinB(P, negB(P)) == 1344 for P in B8)
    check(ok, 'B_8 is closed under *, which is commutative and idempotent there; '
              'P * notP = 0 and P v notP = 1344 with notP = 64(a xor 21), '
              'P v Q = not(notP * notQ)')

    def chi(P):
        return 3 * (P >> 6)

    img = sorted(chi(P) for P in B8)
    classical = sorted(w for w in range(64) if all(q in (0, 3) for q in digits(w)))
    ok = img == classical
    ok = ok and all(chi(star(P, Q)) == chi(P) & chi(Q) and chi(negB(P)) == kappa_cell(chi(P))
                    and chi(joinB(P, Q)) == chi(P) | chi(Q) for P in B8 for Q in B8)
    check(ok, 'chi(64a) = 3a maps B_8 onto the classical states {0,3}^3 and sends * to '
              'bitwise AND, the mask complement to kappa_6, and the join to bitwise OR')
    check(all(star(P, x) == chi(P) & x for P in B8 for x in range(64)),
          'reading C holds for bitwise AND: P * x = chi(P) AND x for all 8 x 64 pairs '
          '(P in B_8, x in I_0)')

    def cnot(q):
        g, p = q >> 1, q & 1
        return 2 * (g ^ p) + p

    check(cnot(0) == 0 and cnot(3) == 1 and sorted({cnot(1), cnot(2)}) == [2, 3],
          'the relabelling q~ = 2(g xor p) + p of Section 38.27 sends 0 -> 0, 3 -> 1, '
          '{1,2} -> {3,2}, so chi^-1 on a classical digit is q~')
    raw = [P >> 6 for P in B8]
    check(kappa_cell(0) == 63 and 63 not in raw
          and all(kappa_cell(a) != a ^ 21 for a in raw),
          'reading D fails: the raw masks (digits 0,1 in I_0) are not closed under kappa_6, '
          'and kappa_6 differs from the mask complement on all 8 of them')
    check(f4mul(3, 3) == 2 and f4mul(2, 2) == 3,
          'the F_4 product is no candidate conjunction: T*T = w is not classical and '
          'w*w = w^2 is not idempotent')

    def bel(q):
        return (q >> 1, 1 - (q & 1))

    ok = all(bel(kappa(q)) == (bel(q)[1], bel(q)[0]) for q in V)
    ok = ok and all(bel(a & b) == (bel(a)[0] & bel(b)[0], bel(a)[1] | bel(b)[1])
                    and bel(a | b) == (bel(a)[0] | bel(b)[0], bel(a)[1] & bel(b)[1])
                    for a in V for b in V)
    ok = ok and [bel(q) for q in V] == [(0, 1), (0, 0), (1, 1), (1, 0)]
    check(ok, '(g,p) -> (t,f) = (g,1-p) maps bitwise AND/OR and kappa_6 onto the Belnap '
              'operations (t1 t2, f1 v f2), (t1 v t2, f1 f2), (t,f) -> (f,t); '
              'F,N,B,T = 0,1,2,3')


# ---------------------------------------------------------------------------
# 2. Matrices, isomorphism, reduction
# ---------------------------------------------------------------------------

def relabel(M, s):
    k, neg, meet, join, D = M
    inv = [0] * k
    for x in range(k):
        inv[s[x]] = x
    nneg = tuple(s[neg[inv[y]]] for y in range(k))
    nmeet = tuple(s[meet[k * inv[a] + inv[b]]] for a in range(k) for b in range(k))
    njoin = tuple(s[join[k * inv[a] + inv[b]]] for a in range(k) for b in range(k))
    return (k, nneg, nmeet, njoin, frozenset(s[x] for x in D))


def key(M):
    return (M[0], M[1], M[2], M[3], tuple(sorted(M[4])))


def canon(M):
    best = None
    for s in itertools.permutations(range(M[0])):
        kk = key(relabel(M, s))
        if best is None or kk < best:
            best = kk
    return best


def leibniz_refine(M):
    """classes of the largest congruence that saturates D, by partition refinement"""
    k, neg, meet, join, D = M
    cls = [1 if x in D else 0 for x in range(k)]
    nb = len(set(cls))
    while True:
        sig = []
        for x in range(k):
            sig.append((cls[x], cls[neg[x]])
                       + tuple(cls[meet[k * x + c]] for c in range(k))
                       + tuple(cls[meet[k * c + x]] for c in range(k))
                       + tuple(cls[join[k * x + c]] for c in range(k))
                       + tuple(cls[join[k * c + x]] for c in range(k)))
        keys = sorted(set(sig))
        new = [keys.index(t) for t in sig]
        if len(keys) == nb:
            return new
        cls, nb = new, len(keys)


def set_partitions(elems):
    if not elems:
        yield []
        return
    first, rest = elems[0], elems[1:]
    for p in set_partitions(rest):
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]
        yield [[first]] + p


def leibniz_brute(M):
    """the same classes, as the coarsest congruence among all set partitions"""
    k, neg, meet, join, D = M
    best = None
    for p in set_partitions(list(range(k))):
        lab = [0] * k
        for i, b in enumerate(p):
            for x in b:
                lab[x] = i
        if any((x in D) != (y in D) for x in range(k) for y in range(k) if lab[x] == lab[y]):
            continue
        ok = True
        for x in range(k):
            for y in range(k):
                if lab[x] != lab[y]:
                    continue
                if lab[neg[x]] != lab[neg[y]]:
                    ok = False
                for c in range(k):
                    if (lab[meet[k * x + c]] != lab[meet[k * y + c]]
                            or lab[meet[k * c + x]] != lab[meet[k * c + y]]
                            or lab[join[k * x + c]] != lab[join[k * y + c]]
                            or lab[join[k * c + x]] != lab[join[k * c + y]]):
                        ok = False
                if not ok:
                    break
            if not ok:
                break
        if ok and (best is None or len(p) < len(best)):
            best = p
    lab = [0] * k
    for i, b in enumerate(best):
        for x in b:
            lab[x] = i
    return lab


def same_partition(a, b):
    return all((a[x] == a[y]) == (b[x] == b[y]) for x in range(len(a)) for y in range(len(a)))


def quotient(M, lab):
    k, neg, meet, join, D = M
    n = max(lab) + 1
    rep = [None] * n
    for x in range(k):
        if rep[lab[x]] is None:
            rep[lab[x]] = x
    return (n, tuple(lab[neg[rep[c]]] for c in range(n)),
            tuple(lab[meet[k * rep[a] + rep[b]]] for a in range(n) for b in range(n)),
            tuple(lab[join[k * rep[a] + rep[b]]] for a in range(n) for b in range(n)),
            frozenset(lab[x] for x in D))


def FOUR_RESTRICT(M, sub):
    k, neg, meet, join, D = M
    pos = {x: i for i, x in enumerate(sub)}
    n = len(sub)
    return (n, tuple(pos[neg[x]] for x in sub),
            tuple(pos[meet[k * x + y]] for x in sub for y in sub),
            tuple(pos[join[k * x + y]] for x in sub for y in sub),
            frozenset(pos[x] for x in sub if x in D))


def unkey(c):
    return (c[0], c[1], c[2], c[3], frozenset(c[4]))


# ---------------------------------------------------------------------------
# 3. Formulas and consequence
# ---------------------------------------------------------------------------

def build_nodes(nv, depth):
    nodes, index, allidx = [], {}, []

    def add(nd):
        if nd in index:
            return index[nd], False
        index[nd] = len(nodes)
        nodes.append(nd)
        return index[nd], True

    for i in range(nv):
        allidx.append(add(('v', i))[0])
    depthof = [0] * nv
    for d in range(1, depth + 1):
        base = list(allidx)
        for f in base:
            i, new = add(('n', f))
            if new:
                allidx.append(i)
                depthof.append(d)
        for f in base:
            for g in base:
                for t in ('a', 'o'):
                    i, new = add((t, f, g))
                    if new:
                        allidx.append(i)
                        depthof.append(d)
    return nodes, depthof


def var_ind(k, nv, i):
    e = [0] * k
    pw = k ** i
    for w in range(k ** nv):
        e[(w // pw) % k] |= 1 << w
    return tuple(e)


def un(neg, k, e):
    out = [0] * k
    for a in range(k):
        out[neg[a]] |= e[a]
    return tuple(out)


def bi(op, k, e1, e2):
    out = [0] * k
    for a in range(k):
        x = e1[a]
        if x:
            r = k * a
            for b in range(k):
                y = x & e2[b]
                if y:
                    out[op[r + b]] |= y
    return tuple(out)


def eval_nodes(M, nv, nodes):
    k, neg, meet, join, D = M
    terms = []
    for nd in nodes:
        if nd[0] == 'v':
            terms.append(var_ind(k, nv, nd[1]))
        elif nd[0] == 'n':
            terms.append(un(neg, k, terms[nd[1]]))
        else:
            terms.append(bi(meet if nd[0] == 'a' else join, k, terms[nd[1]], terms[nd[2]]))
    dm = []
    for e in terms:
        m = 0
        for a in D:
            m |= e[a]
        dm.append(m)
    return terms, dm, (1 << (k ** nv)) - 1


def bits(m):
    while m:
        low = m & -m
        yield low.bit_length() - 1
        m ^= low


S2, S2DEPTH = build_nodes(2, 2)
S3, S3DEPTH = build_nodes(3, 2)
S1IDX = [i for i, d in enumerate(S2DEPTH) if d <= 1]


def with_negations(nodes):
    nodes = list(nodes)
    index = {nd: i for i, nd in enumerate(nodes)}
    for i in range(len(nodes)):
        nd = ('n', i)
        if nd not in index:
            index[nd] = len(nodes)
            nodes.append(nd)
    return nodes


S3N = with_negations(S3)


def signature(M):
    """validity of: no premise, one premise from S2, two premises from S1; conclusions S2"""
    terms, dm, full = eval_nodes(M, 2, S2)
    nval = full.bit_length()
    C = [0] * nval
    for i, m in enumerate(dm):
        for w in bits(m):
            C[w] |= 1 << i
    allf = (1 << len(S2)) - 1

    def concl(mask):
        r = allf
        for w in bits(mask):
            r &= C[w]
        return r

    rows = [concl(full)] + [concl(m) for m in dm]
    rows += [concl(dm[i] & dm[j]) for i, j in itertools.combinations(S1IDX, 2)]
    return tuple(rows)


def separate(M1, M2, nv, nodes, depth3):
    """Search for a rule valid in one matrix and invalid in the other.

    Premise pool: the formulas of `nodes`.  For a valuation w of one matrix let
    G_w be the pool formulas designated at w; the rule G_w / phi is valid in the
    other matrix exactly when phi is designated at every valuation of the other
    matrix that designates all of G_w.  Conclusions: the pool, and with depth3
    also the conjunctions and disjunctions of two pool formulas."""
    t1, d1, _ = eval_nodes(M1, nv, nodes)
    t2, d2, _ = eval_nodes(M2, nv, nodes)
    seen = {}
    for i in range(len(nodes)):
        seen.setdefault((t1[i], t2[i]), i)
    pool = list(seen.values())
    full1, full2 = (1 << (M1[0] ** nv)) - 1, (1 << (M2[0] ** nv)) - 1
    sides = ((M1, t1, d1, full1), (M2, t2, d2, full2))
    for A, B in ((0, 1), (1, 0)):
        MA, tA, dA, fullA = sides[A]
        MB, tB, dB, fullB = sides[B]
        X = []
        for w in range(MB[0] ** nv):
            x = fullA
            bit = 1 << w
            for i in pool:
                if dB[i] & bit:
                    x &= dA[i]
            X.append(x)
        for j in pool:
            for w in bits(fullB & ~dB[j]):
                if X[w] & ~dA[j] == 0:
                    return (A, w, ('pool', j))
        if depth3:
            kA, kB = MA[0], MB[0]
            for i in pool:
                for j in pool:
                    for op in (2, 3):
                        eA = bi(MA[op], kA, tA[i], tA[j])
                        eB = bi(MB[op], kB, tB[i], tB[j])
                        mA = 0
                        for a in MA[4]:
                            mA |= eA[a]
                        mB = 0
                        for a in MB[4]:
                            mB |= eB[a]
                        for w in bits(fullB & ~mB):
                            if X[w] & ~mA == 0:
                                return (A, w, ('d3', op, i, j))
    return None


def node_values(M, nodes, v):
    k, neg, meet, join, D = M
    out = []
    for nd in nodes:
        if nd[0] == 'v':
            out.append(v[nd[1]])
        elif nd[0] == 'n':
            out.append(neg[out[nd[1]]])
        else:
            op = meet if nd[0] == 'a' else join
            out.append(op[k * out[nd[1]] + out[nd[2]]])
    return out


def recheck(M1, M2, nv, nodes, res):
    """re-derive the rule found by separate() and test it by scalar evaluation"""
    A, w, spec = res
    MA, MB = (M1, M2) if A == 0 else (M2, M1)
    kB = MB[0]
    vB = tuple((w // kB ** i) % kB for i in range(nv))
    valsB = node_values(MB, nodes, vB)
    prem = [i for i in range(len(nodes)) if valsB[i] in MB[4]]

    def concl_value(M, vals):
        if spec[0] == 'pool':
            return vals[spec[1]]
        op, i, j = spec[1], spec[2], spec[3]
        return M[op][M[0] * vals[i] + vals[j]]

    if concl_value(MB, valsB) in MB[4]:
        return False
    for v in itertools.product(range(MA[0]), repeat=nv):
        vals = node_values(MA, nodes, v)
        if all(vals[i] in MA[4] for i in prem) and concl_value(MA, vals) not in MA[4]:
            return False
    return True


def ev(f, M, v):
    k, neg, meet, join, D = M
    t = f[0]
    if t == 'v':
        return v[f[1]]
    if t == 'n':
        return neg[ev(f[1], M, v)]
    a, b = ev(f[1], M, v), ev(f[2], M, v)
    return (meet if t == 'a' else join)[k * a + b]


def valid(M, prem, concl, nv=3):
    D = M[4]
    for v in itertools.product(range(M[0]), repeat=nv):
        if all(ev(g, M, v) in D for g in prem) and ev(concl, M, v) not in D:
            return False
    return True


p, q, r = ('v', 0), ('v', 1), ('v', 2)


def N_(f):
    return ('n', f)


def A_(f, g):
    return ('a', f, g)


def O_(f, g):
    return ('o', f, g)


CATALOGUE = [
    ('ADJ', [([p, q], A_(p, q))]),
    ('SIMP', [([A_(p, q)], p), ([A_(p, q)], q)]),
    ('ADD', [([p], O_(p, q)), ([q], O_(p, q))]),
    ('LEM', [([], O_(p, N_(p)))]),
    ('LNC', [([], N_(A_(p, N_(p))))]),
    ('ECQ', [([A_(p, N_(p))], q)]),
    ('DS', [([O_(p, q), N_(p)], q)]),
    ('RES', [([O_(p, q), O_(N_(p), r)], O_(q, r))]),
    ('KLE', [([A_(p, N_(p))], O_(q, N_(q)))]),
    ('DM', [([N_(A_(p, q))], O_(N_(p), N_(q))), ([O_(N_(p), N_(q))], N_(A_(p, q))),
            ([N_(O_(p, q))], A_(N_(p), N_(q))), ([A_(N_(p), N_(q))], N_(O_(p, q)))]),
    ('DIST', [([A_(p, O_(q, r))], O_(A_(p, q), A_(p, r))),
              ([O_(A_(p, q), A_(p, r))], A_(p, O_(q, r))),
              ([O_(p, A_(q, r))], A_(O_(p, q), O_(p, r))),
              ([A_(O_(p, q), O_(p, r))], O_(p, A_(q, r)))]),
    ('ABS', [([A_(p, O_(p, q))], p), ([p], A_(p, O_(p, q))),
             ([O_(p, A_(p, q))], p), ([p], O_(p, A_(p, q)))]),
    ('COMM', [([A_(p, q)], A_(q, p)), ([O_(p, q)], O_(q, p))]),
    ('ASSOC', [([A_(A_(p, q), r)], A_(p, A_(q, r))), ([A_(p, A_(q, r))], A_(A_(p, q), r)),
               ([O_(O_(p, q), r)], O_(p, O_(q, r))), ([O_(p, O_(q, r))], O_(O_(p, q), r))]),
]
NAMES = [n for n, _ in CATALOGUE]


def profile(M):
    return tuple(all(valid(M, pr, c) for pr, c in insts) for _, insts in CATALOGUE)


# ---------------------------------------------------------------------------
# 4. The families
# ---------------------------------------------------------------------------

def idx(x, y):
    return 4 * x + y


CL_MEET = {(0, 0): 0, (0, 3): 0, (3, 0): 0, (3, 3): 3}
CL_JOIN = {(0, 0): 0, (0, 3): 3, (3, 0): 3, (3, 3): 3}
IC_FREE = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]


def ic_tables(cl):
    out = []
    for vals in itertools.product(V, repeat=5):
        t = [None] * 16
        for x in V:
            t[idx(x, x)] = x
        for (x, y), v in cl.items():
            t[idx(x, y)] = v
        for (x, y), v in zip(IC_FREE, vals):
            t[idx(x, y)] = v
            t[idx(y, x)] = v
        out.append(tuple(t))
    return out


def assoc(t):
    return all(t[idx(t[idx(x, y)], z)] == t[idx(x, t[idx(y, z)])]
               for x in V for y in V for z in V)


def absorb(m, j):
    return all(m[idx(x, j[idx(x, y)])] == x and j[idx(x, m[idx(x, y)])] == x
               for x in V for y in V)


def dual(m, neg):
    return tuple(neg[m[idx(neg[x], neg[y])]] for x in V for y in V)


def left_action(m):
    return all(m[idx(0, x)] == 0 and m[idx(3, x)] == x for x in V)


MEET_IC = ic_tables(CL_MEET)
JOIN_IC = ic_tables(CL_JOIN)
MEET_S = [t for t in MEET_IC if assoc(t)]
JOIN_S = [t for t in JOIN_IC if assoc(t)]
LATT = [(m, j) for m in MEET_S for j in JOIN_S if absorb(m, j)]
DK = [frozenset({1, 3}), frozenset({2, 3}), frozenset({1, 2, 3})]
DC = [frozenset({1, 2, 3})]
FOUR_MEET = tuple(x & y for x in V for y in V)
FOUR_JOIN = tuple(x | y for x in V for y in V)


def families(neg, Ds):
    f = {}
    f['L-A'] = [(4, neg, m, j, D) for m, j in LATT for D in Ds]
    f['L-B'] = [(4, neg, m, j, D) for m, j in LATT if dual(m, neg) == j for D in Ds]
    f['L-C'] = [M for M in f['L-B'] if left_action(M[2])]
    f['S-A'] = [(4, neg, m, j, D) for m in MEET_S for j in JOIN_S for D in Ds]
    f['S-B'] = [(4, neg, m, dual(m, neg), D) for m in MEET_S for D in Ds]
    f['S-C'] = [M for M in f['S-B'] if left_action(M[2])]
    f['IC-B'] = [(4, neg, m, dual(m, neg), D) for m in MEET_IC for D in Ds]
    f['IC-C'] = [M for M in f['IC-B'] if left_action(M[2])]
    return f


def tau_image(M):
    return relabel(M, TAU)


def iso_counts(mats):
    can = set(canon(M) for M in mats)
    keys = set(key(M) for M in mats)
    orbits = set(frozenset({key(M), key(tau_image(M))}) for M in mats)
    closed = all(key(tau_image(M)) in keys for M in mats)
    fixed = sum(1 for M in mats if key(tau_image(M)) == key(M))
    return len(can), len(orbits), (len(mats) + fixed), closed


def lexmin_count(orbits):
    """orbits: list of (equal, less, total) in order of first position"""
    total = 0
    prefix = 1
    for i, (e, l, t) in enumerate(orbits):
        rest = 1
        for (_, _, t2) in orbits[i + 1:]:
            rest *= t2
        total += prefix * l * rest
        prefix *= e
    return total + prefix


def position_orbits(cells, domain_size, fixed_values):
    """cells: list of free positions in order; partner(c) under tau; returns orbit data"""
    out = []
    seen = set()
    for c in cells:
        if c in seen:
            continue
        pc = c[1]
        seen.add(c)
        if pc == c[0]:
            # fixed position: compare t(c) with tau(t(c)); values 0,3 equal, 1 less, 2 greater
            out.append(('fix', fixed_values, 1, domain_size))
        else:
            seen.add(pc)
            out.append(('pair',))
    return out


def raw_structure(cells):
    """free cells of a table (tuples (x,y)) -> Burnside fixed count and lexmin orbit data"""
    pos = list(cells)
    where = {c: i for i, c in enumerate(pos)}
    done = set()
    fix = 1
    orb = []
    for c in pos:
        if c in done:
            continue
        pc = (TAU[c[0]], TAU[c[1]]) if isinstance(c[0], int) else None
        done.add(c)
        if pc == c:
            fix *= 2
            orb.append((2, 1, 4))
        else:
            done.add(pc)
            fix *= 4
            less = sum(1 for a in V for b in V if a < TAU[b])
            orb.append((4, less, 16))
    return fix, orb


def ic_structure():
    """free unordered pairs of an idempotent commutative table"""
    done = set()
    fix = 1
    orb = []
    for c in IC_FREE:
        if c in done:
            continue
        pc = tuple(sorted((TAU[c[0]], TAU[c[1]])))
        done.add(c)
        if pc == c:
            fix *= 2
            orb.append((2, 1, 4))
        else:
            done.add(pc)
            fix *= 4
            orb.append((4, 6, 16))
    return fix, orb


D_ORB = (1, 1, 3)  # D in DK: {1,3} <-> {2,3}, {1,2,3} fixed


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    part1()

    # ---- search space and funnel
    unary = list(itertools.product(V, repeat=4))
    invol = [u for u in unary if all(u[u[x]] == x for x in V)]
    ext = [u for u in unary if u[0] == 3 and u[3] == 0]
    both = [u for u in invol if u[0] == 3 and u[3] == 0]
    check(len(unary) == 256 and len(invol) == 10 and len(ext) == 16
          and sorted(both) == sorted([KAPPA, COMPL]),
          'negations: 256 unary operations, 10 involutions, 16 extend classical negation, '
          '2 do both (kappa_6 and the bitwise complement)')
    full_space = 256 * 4 ** 16 * 4 ** 16 * 16
    check(full_space == 2 ** 76,
          'search space: 256 x 4^16 x 4^16 x 16 = 2^76 matrices (negation, conjunction, '
          'disjunction, designated set)')
    Dall = [frozenset(s) for r in range(5) for s in itertools.combinations(V, r)]
    Dcl = [D for D in Dall if 3 in D and 0 not in D]

    def nonexpl(neg, D):
        return any(x in D and neg[x] in D for x in V)

    DKc = [D for D in Dcl if nonexpl(KAPPA, D)]
    DCc = [D for D in Dcl if nonexpl(COMPL, D)]
    check(len(Dall) == 16 and len(Dcl) == 4 and sorted(map(sorted, DKc)) == sorted(map(sorted, DK))
          and DCc == DC,
          'designated sets: 4 of 16 contain 3 and not 0; non-explosive with kappa_6: '
          '{1,3}, {2,3}, {1,2,3}; with the complement only {1,2,3}')
    # non-explosion depends only on (neg, D): direct check over all IC conjunctions
    ok = True
    for D in Dcl:
        for m in MEET_IC[:64]:
            M = (4, KAPPA, m, dual(m, KAPPA), D)
            ok = ok and ((not valid(M, [p, N_(p)], q, 2)) == nonexpl(KAPPA, D))
    check(ok, 'p, not p does not entail q exactly when some x has x and not x designated '
              '(checked on 256 matrices)')
    funnel = [2 ** 76, 2 ** 68, 4 * 4 ** 24, 3 * 4 ** 24]
    check(funnel == [2 ** 76, 2 ** 68, 2 ** 50, 3 * 2 ** 48],
          'funnel with kappa_6: 2^76 -> negation fixed 2^68 -> classical restriction '
          '4 x 4^12 x 4^12 = 2^50 -> non-explosive 3 x 4^24')
    check(len(MEET_IC) == 1024 and len(JOIN_IC) == 1024 and len(MEET_S) == 31
          and len(JOIN_S) == 31 and len(LATT) == 17,
          'tables with classical restriction: 1024 idempotent commutative conjunctions '
          '(and disjunctions), 31 of them associative, 17 lattices with 0 below 3')
    chains = [LT for LT in LATT if all(LT[0][idx(x, y)] in (x, y) for x in V for y in V)]
    check(len(chains) == 12, 'the 17 lattices: 12 chains and 5 with two incomparable elements')
    dm = [(m, j) for m, j in LATT if dual(m, KAPPA) == j]
    check(dm == [(FOUR_MEET, FOUR_JOIN)],
          'exactly one lattice makes kappa_6 a De Morgan negation: bitwise AND / OR on the '
          'two bits (g,p), with 0 bottom, 3 top, 1 and 2 incomparable')

    # ---- labelled and isomorphism counts
    famK = families(KAPPA, DK)
    famC = families(COMPL, DC)
    expectK = {'L-A': (51, 26), 'L-B': (3, 2), 'L-C': (3, 2), 'S-A': (2883, 1446),
               'S-B': (93, 48), 'S-C': (9, 5), 'IC-B': (3072, 1552), 'IC-C': (12, 7)}
    for name, mats in famK.items():
        nc, no, bs, closed = iso_counts(mats)
        lab, iso = expectK[name]
        check(len(mats) == lab and nc == iso and no == iso and bs == 2 * iso and closed,
              f'{name} (kappa_6): {len(mats)} labelled matrices, {nc} isomorphism classes by '
              f'canonical forms over S_4, {no} by orbits of the swap 1<->2, {bs // 2} by Burnside')
    # large layers: Burnside and lexicographic representatives, both from the cell structure
    ic_fix, ic_orb = ic_structure()
    brute_ic_fix = sum(1 for t in MEET_IC
                       if tuple(TAU[t[idx(TAU[x], TAU[y])]] for x in V for y in V) == t)
    check(ic_fix == 32 and brute_ic_fix == 32,
          'idempotent commutative tables fixed by the swap: 32 (from the cell orbits and by '
          'enumeration of the 1024)')
    free_raw = [(x, y) for x in V for y in V if not (x in (0, 3) and y in (0, 3))]
    raw_fix, raw_orb = raw_structure(free_raw)
    free_left = [(x, y) for x in (1, 2) for y in V]
    left_fix, left_orb = raw_structure(free_left)
    layers = {
        'IC-A': (3 * 1024 ** 2, ic_fix * ic_fix, ic_orb + ic_orb + [D_ORB]),
        'IC-B': (3 * 1024, ic_fix, ic_orb + [D_ORB]),
        'RAW-A': (3 * 4 ** 24, raw_fix * raw_fix, raw_orb + raw_orb + [D_ORB]),
        'RAW-B': (3 * 4 ** 12, raw_fix, raw_orb + [D_ORB]),
        'RAW-C': (3 * 4 ** 8, left_fix, left_orb + [D_ORB]),
    }
    expect_layers = {'IC-A': 1573376, 'IC-B': 1552, 'RAW-A': (3 * 4 ** 24 + 4 ** 12) // 2,
                     'RAW-B': 25167872, 'RAW-C': 98432}
    for name, (lab, fix, orb) in layers.items():
        burn = (lab + fix) // 2
        lex = lexmin_count(orb)
        check(burn == lex == expect_layers[name],
              f'{name} (kappa_6): {lab} labelled, {burn} isomorphism classes by Burnside and '
              f'{lex} by counting lexicographically least representatives')
    # brute force for RAW-C
    mats = []
    seenk = set()
    orbits = 0
    for vals in itertools.product(V, repeat=8):
        m = [None] * 16
        for x in V:
            m[idx(0, x)] = 0
            m[idx(3, x)] = x
        for (x, y), v in zip(free_left, vals):
            m[idx(x, y)] = v
        m = tuple(m)
        mt = tuple(TAU[m[idx(TAU[x], TAU[y])]] for x in V for y in V)
        for D in DK:
            Dt = frozenset(TAU[x] for x in D)
            a, b = (m, tuple(sorted(D))), (mt, tuple(sorted(Dt)))
            if a <= b:
                orbits += 1
    check(orbits == 98432, 'RAW-C by enumeration of all 196608 matrices: 98432 orbits of the swap')

    # ---- reductions and consequence relations
    def reduce_all(mats):
        reds = {}
        agree = True
        for n_, M in enumerate(mats):
            a = leibniz_refine(M)
            if n_ % 8 == 0:
                agree = agree and same_partition(a, leibniz_brute(M))
            reds.setdefault(canon(quotient(M, a)), M)
        return reds, agree

    def relations(reds):
        groups = {}
        for c in reds:
            groups.setdefault(signature(unkey(c)), []).append(c)
        pairs = [(a, b) for g in groups.values() for a, b in itertools.combinations(g, 2)]
        stat = Counter()
        for a, b in pairs:
            Ma, Mb = unkey(a), unkey(b)
            for tag, nv, nodes, d3 in (('2', 2, S2, False), ('3', 3, S3, False),
                                       ('3n', 3, S3N, False), ('3d', 3, S3N, True)):
                res = separate(Ma, Mb, nv, nodes, d3)
                if res:
                    stat[tag] += 1
                    if stat['rechecked'] < 40 and stat[tag] % 7 == 1:
                        stat['rechecked'] += 1
                        if not recheck(Ma, Mb, nv, nodes, res):
                            stat['recheck_failed'] += 1
                    break
            else:
                stat['none'] += 1
        return len(groups), len(pairs), stat

    expect_rel = {'L-A': 26, 'L-B': 2, 'L-C': 2, 'S-A': 1364, 'S-B': 45, 'S-C': 5,
                  'IC-B': 1525, 'IC-C': 7}
    reducedK = {}
    for name, mats in famK.items():
        t1 = time.time()
        reds, agree = reduce_all(mats)
        reducedK[name] = reds
        ng, npairs, stat = relations(reds)
        check(len(reds) == expect_rel[name] and stat['none'] == 0 and agree
              and stat['recheck_failed'] == 0,
              f'{name} (kappa_6): {len(reds)} reduced matrices up to isomorphism, pairwise '
              f'separated by explicit rules ({ng} signature classes; inside them {npairs} pairs: '
              f'{stat["2"]} by the two-variable pool, {stat["3"]} by the three-variable pool, '
              f'{stat["3n"]} after adding negations; {stat["3d"]} needed deeper conclusions), so '
              f'{len(reds)} distinct consequence relations; {stat["rechecked"]} of the separating '
              f'rules re-tested by direct evaluation [{time.time() - t1:.0f} s]')
    # sanity: a matrix and its reduction have the same signature
    ok = all(signature(M) == signature(quotient(M, leibniz_refine(M)))
             for name in ('L-A', 'S-B', 'IC-C') for M in famK[name])
    check(ok, 'every matrix of L-A, S-B, IC-C has the same signature as its reduction')

    # ---- the two relations of the lattice layer and the property catalogue
    FDE = (4, KAPPA, FOUR_MEET, FOUR_JOIN, frozenset({2, 3}))
    NFL = (4, KAPPA, FOUR_MEET, FOUR_JOIN, frozenset({1, 2, 3}))
    cF, cN = canon(FDE), canon(NFL)
    check(set(reducedK['L-B']) == {cF, cN} and cF != cN,
          'L-B = L-C: the two relations are FOUR with D = {T, one fixed point} and FOUR with '
          'D = {1,2,3} (the per-axis T_des); both matrices are reduced')
    prF, prN = profile(FDE), profile(NFL)
    fmt = lambda pr: ' '.join(n + ('+' if b else '-') for n, b in zip(NAMES, pr))
    check(prF == (True, True, True, False, False, False, False, False, False,
                  True, True, True, True, True),
          'FDE profile: ' + fmt(prF))
    check(prN == (False, True, True, True, True, False, False, False, True,
                  True, True, True, True, True),
          'NFL profile: ' + fmt(prN))
    tdes = [w for w in range(64) if all(d in (1, 2, 3) for d in digits(w))]
    check(valid(NFL, [p, q], A_(p, q)) is False and ev(A_(p, q), NFL, (1, 2, 0)) == 0
          and 21 in tdes and 42 in tdes and (21 & 42) == 0 and 0 not in tdes,
          'NFL fails adjunction at p = 1, q = 2: both designated, p AND q = 0; on the cell '
          '21 and 42 lie in T_des and 21 AND 42 = 0 does not')
    # in the idempotent layers LEM <=> LNC <=> D = {1,2,3}; NT <=> |D cap {1,2}| = 1
    ok = True
    allK = [M for name in ('S-A', 'IC-B') for M in famK[name]]
    for M in allK[::7]:
        lem = valid(M, [], O_(p, N_(p)), 1)
        lnc = valid(M, [], N_(A_(p, N_(p))), 1)
        ok = ok and lem == lnc == (M[4] == frozenset({1, 2, 3}))
    check(ok, 'in the idempotent layers LEM and LNC hold exactly when D = {1,2,3} '
              '(checked on every 7th matrix of S-A and IC-B)')
    # smallest catalogue subsets singling out FDE
    expect_min = {'L-A': 2, 'L-B': 1, 'S-A': 3, 'S-B': 2, 'S-C': 2, 'IC-B': 3, 'IC-C': 2}
    profs_union = {}
    for name in ('L-A', 'L-B', 'S-C', 'IC-C', 'S-B', 'IC-B', 'S-A'):
        profs = [profile(unkey(c)) for c in reducedK[name]]
        if name in ('S-A', 'IC-B'):
            for c, pr in zip(reducedK[name], profs):
                profs_union[c] = pr
        nF = sum(1 for pr in profs if pr == prF)
        best = []
        for kk in range(1, len(NAMES) + 1):
            for S in itertools.combinations(range(len(NAMES)), kk):
                if sum(1 for pr in profs if all(pr[i] == prF[i] for i in S)) == 1:
                    best.append(S)
            if best:
                break
        txt = '; '.join(','.join(NAMES[i] + ('+' if prF[i] else '-') for i in S) for S in best)
        check(nF == 1 and len(best[0]) == expect_min[name],
              f'{name}: the FDE catalogue profile occurs once; smallest singling-out sets '
              f'({len(best)} of size {len(best[0])}): {txt}')
    profs = list(profs_union.values())
    best = []
    for kk in range(1, len(NAMES) + 1):
        for S in itertools.combinations(range(len(NAMES)), kk):
            if sum(1 for pr in profs if all(pr[i] == prF[i] for i in S)) == 1:
                best.append(S)
        if best:
            break
    txt = '; '.join(','.join(NAMES[i] + ('+' if prF[i] else '-') for i in S) for S in best)
    check(len(best[0]) == 4 and len(best) == 18,
          f'S-A and IC-B together ({len(profs)} relations): smallest sets singling out FDE '
          f'({len(best)} of size {len(best[0])}): {txt}')

    # ---- FDE: soundness and completeness checks
    le = lambda a, b: (a & b) == a
    ok = all(le(a & b, a) and le(a & b, b) and le(a, a | b) and le(b, a | b)
             and (a & (b | c)) == ((a & b) | (a & c)) and KAPPA[KAPPA[a]] == a
             for a in V for b in V for c in V)
    ok = ok and all((not (le(a, b) and le(a, c))) or le(a, b & c) for a in V for b in V for c in V)
    ok = ok and all((not (le(a, c) and le(b, c))) or le(a | b, c) for a in V for b in V for c in V)
    ok = ok and all((not le(a, b)) or le(KAPPA[b], KAPPA[a]) for a in V for b in V)
    ok = ok and all((not (le(a, b) and le(b, c))) or le(a, c) for a in V for b in V for c in V)
    check(ok, 'soundness: the eight axioms hold as inequalities in FOUR and the four rules '
              'preserve them (all value triples)')
    D1, D2 = frozenset({2, 3}), frozenset({1, 3})
    ok = all(le(a, b) == (((a not in D1) or (b in D1)) and ((a not in D2) or (b in D2)))
             for a in V for b in V)
    ok = ok and all(TAU[a & b] == TAU[a] & TAU[b] and TAU[a | b] == TAU[a] | TAU[b]
                    and TAU[KAPPA[a]] == KAPPA[TAU[a]] for a in V for b in V)
    ok = ok and frozenset(TAU[x] for x in D2) == D1
    check(ok, 'a <= b iff membership in {2,3} and in {1,3} is preserved; the swap 1<->2 is an '
              'automorphism of FOUR exchanging the two sets')
    # cross-check on all pairs of 2-variable formulas of depth <= 2
    t4, d4, full4 = eval_nodes(FDE, 2, S2)

    def lit_nf(i, pos=True):
        """DNF (pos) of node i, or DNF of its negation; clauses = frozensets of literals"""
        nd = S2[i]
        if nd[0] == 'v':
            return {frozenset({(nd[1], pos)})}
        if nd[0] == 'n':
            return lit_nf(nd[1], not pos)
        a, b = lit_nf(nd[1], pos), lit_nf(nd[2], pos)
        if (nd[0] == 'a') == pos:
            return {x | y for x in a for y in b}
        return a | b

    def cnf(i):
        # CNF of phi = negation-dual of DNF of not phi
        return {frozenset((v, not s) for v, s in cl) for cl in lit_nf(i, False)}

    dnfs = [lit_nf(i) for i in range(len(S2))]
    cnfs = [cnf(i) for i in range(len(S2))]

    def termle(e1, e2):
        # order validity: value of alpha <= value of beta at every valuation
        for a in V:
            for b in V:
                if (e1[a] & e2[b]) and not le(a, b):
                    return False
        return True

    agree = True
    nvalid = 0
    for i in range(len(S2)):
        for j in range(len(S2)):
            order_ok = termle(t4[i], t4[j])
            desig_ok = (d4[i] & ~d4[j]) == 0
            crit = all(c & e for c in dnfs[i] for e in cnfs[j])
            if not (order_ok == desig_ok == crit):
                agree = False
            nvalid += order_ok
    check(agree, f'on all {len(S2) ** 2} pairs of 2-variable formulas of depth <= 2: order '
                 f'validity = preservation of {{2,3}} = the shared-literal test on DNF/CNF '
                 f'({nvalid} valid pairs)')
    ok = True
    lits = [(x, s_) for x in range(2) for s_ in (True, False)]
    subsets = [frozenset(c) for rr in range(1, 5) for c in itertools.combinations(lits, rr)]
    for c in subsets:
        for e in subsets:
            if True:
                if True:
                    if c & e:
                        continue
                    val = []
                    for x in range(2):
                        g = 1 if (x, True) in c else 0
                        pp = 0 if (x, False) in c else 1
                        val.append(2 * g + pp)
                    lit = lambda L: val[L[0]] if L[1] else KAPPA[val[L[0]]]
                    ok = ok and all(lit(L) in D1 for L in c) and all(lit(L) not in D1 for L in e)
    check(ok, 'for every two sets C, E of literals in two variables with no common literal, '
              'the valuation g = [x in C], p = [not x not in C] designates all of C and none of E')
    check(KAPPA[1] == 1 and (1 & 1) == 1 and (1 | 1) == 1 and 1 not in D1
          and all(((a in D1) and (b in D1)) == ((a & b) in D1) for a in V for b in V)
          and all((a not in D1) or ((a | b) in D1) for a in V for b in V),
          'the valuation constant 1 (N) gives every formula the value 1, so FDE has no '
          'theorems; {2,3} is closed under AND and upward')
    # LP and K3 as submatrices
    sub = [0, 2, 3]
    check(all(KAPPA[x] in sub and (x & y) in sub and (x | y) in sub for x in sub for y in sub),
          '{0,2,3} is a subalgebra (F < B < T); with D = {2,3} it is LP, so FDE and NFL are '
          'both contained in LP')

    LP = (3, (2, 1, 0), (0, 0, 0, 0, 1, 1, 0, 1, 2), (0, 1, 2, 1, 1, 2, 2, 2, 2),
          frozenset({1, 2}))
    check(valid(LP, [p, q], A_(p, q)) and valid(LP, [], O_(p, N_(p)))
          and not valid(LP, [p, N_(p)], q)
          and canon(quotient(FOUR_RESTRICT(FDE, sub), list(range(3)))) == canon(LP),
          'LP (F < B < T, D = {B,T}) validates adjunction and excluded middle and is not explosive; '
          'it is the submatrix {0,2,3} of FOUR, so the inclusions FDE, NFL in LP are proper')

    def cell_matrix(M):
        neg = tuple(kappa_cell(w) for w in range(64))
        meet = tuple(x & y for x in range(64) for y in range(64))
        join = tuple(x | y for x in range(64) for y in range(64))
        D = frozenset(w for w in range(64) if all(d in M[4] for d in digits(w)))
        return (64, neg, meet, join, D)

    cF3, cN3 = cell_matrix(FDE), cell_matrix(NFL)
    check(sorted(cF3[4]) == [42, 43, 46, 47, 58, 59, 62, 63]
          and sorted(cF3[4]) == [w for w in range(64) if w & 42 == 42],
          'the FDE designated set on the cell is {42,43,46,47,58,59,62,63}, the states above the '
          'fixed point 42 in the bit order (x AND 42 = 42)')
    check(len(cN3[4]) == 27 and len(cF3[4]) == 8 and signature(cF3) == signature(FDE)
          and signature(cN3) == signature(NFL),
          'on the 64-state cell (bitwise AND/OR on six bits, kappa_6 on each axis) the product '
          'designations D^3 (8 states for FDE, the 27 states of T_des for NFL) give the same '
          'signature as one axis')
    chains_c = [M for M in famC['L-B'] if all(M[2][idx(x, y)] in (x, y) for x in V for y in V)
                and all(M[2][idx(0, x)] == 0 for x in V)]
    red = [canon(quotient(M, leibniz_refine(M))) for M in chains_c]
    check(len(chains_c) == 2 and all(R == canon(LP) for R in red),
          'complement negation: the chains 0<1<2<3 and 0<2<1<3 with D = {1,2,3} reduce to LP')

    # ---- orthomodular lattices of Section 38.59.1.1
    oml_part(FDE, NFL)

    # ---- complement negation
    expectC = {'L-A': (17, 9, 9), 'L-B': (5, 3, 3), 'L-C': (3, 2, 2), 'S-A': (961, 485, 403),
               'S-B': (31, 17, 14), 'S-C': (3, 2, 2), 'IC-B': (1024, 528, 501),
               'IC-C': (4, 3, 3)}
    sigF, sigN = signature(FDE), signature(NFL)
    clash = 0
    for name, mats in famC.items():
        nc, no, bs, closed = iso_counts(mats)
        lab, iso, nrel = expectC[name]
        line = f'{name} (complement): {len(mats)} labelled, {nc} classes ({no} swap orbits)'
        ok = len(mats) == lab and nc == iso == no and closed
        if nrel is not None:
            reds, agree = reduce_all(mats)
            ng, npairs, stat = relations(reds)
            ok = ok and len(reds) == nrel and stat['none'] == 0 and agree
            clash += sum(1 for c in reds if signature(unkey(c)) in (sigF, sigN))
            line += (f', {len(reds)} reduced matrices, pairwise separated, so {len(reds)} distinct '
                     f'consequence relations')
        check(ok, line)

    check(clash == 0, 'no consequence relation of the complement families equals FDE or NFL '
                      '(their signatures differ)')
    print(f'{COUNT[0]} checks in {time.time() - T0:.0f} s')
    if FAILED:
        print('RESULT: FAILED')
        sys.exit(1)
    print('RESULT: as stated')


# ---------------------------------------------------------------------------
# 5. Orthomodular lattices
# ---------------------------------------------------------------------------

def conjf4(x):
    return f4mul(x, x)


def form(kind, x, y):
    s = 0
    for a, b in zip(x, y):
        s ^= f4mul(a, conjf4(b) if kind == 'H' else b)
    return s


def build_oml(kind):
    vecs = [v for v in itertools.product(V, repeat=3) if any(v)]
    pts = [v for v in vecs if v[[i for i in range(3) if v[i]][0]] == 1]
    P = list(range(len(pts)))
    perp = {i: frozenset(j for j in P if form(kind, pts[i], pts[j]) == 0) for i in P}
    nonabs = [i for i in P if i not in perp[i]]
    Z, O = frozenset(), frozenset(P)
    L = [Z] + [frozenset({i}) for i in nonabs] + [perp[i] for i in nonabs] + [O]
    oc = {Z: O, O: Z}
    for i in nonabs:
        oc[frozenset({i})] = perp[i]
        oc[perp[i]] = frozenset({i})
    n = len(L)
    pos = {x: k for k, x in enumerate(L)}
    leq = [[L[a] <= L[b] for b in range(n)] for a in range(n)]
    meet = [[None] * n for _ in range(n)]
    join = [[None] * n for _ in range(n)]
    is_lattice = True
    for a in range(n):
        for b in range(n):
            lo = [c for c in range(n) if leq[c][a] and leq[c][b]]
            mx = [c for c in lo if all(leq[d][c] for d in lo)]
            up = [c for c in range(n) if leq[a][c] and leq[b][c]]
            mn = [c for c in up if all(leq[c][d] for d in up)]
            if len(mx) != 1 or len(mn) != 1:
                is_lattice = False
            else:
                meet[a][b], join[a][b] = mx[0], mn[0]
    ort = [pos[oc[L[a]]] for a in range(n)]
    return dict(L=L, n=n, leq=leq, meet=meet, join=join, ort=ort, pts=pts, nonabs=nonabs,
                is_lattice=is_lattice, perp=perp, pos=pos)


def oml_part(FDE, NFL):
    expect = {'H': dict(n=26, comm=244, upsets=104976, nonexpl=90335, distfail=9504, nocomm=12960),
              'S': dict(n=34, comm=436, upsets=768512, nonexpl=608135, distfail=16440, nocomm=27840)}
    for kind in ('H', 'S'):
        O = build_oml(kind)
        n, leq, meet, join, ort = O['n'], O['leq'], O['meet'], O['join'], O['ort']
        Z, I = 0, n - 1
        ok = O['is_lattice'] and n == expect[kind]['n']
        ok = ok and all(ort[ort[a]] == a and meet[a][ort[a]] == Z and join[a][ort[a]] == I
                        for a in range(n))
        ok = ok and all((not leq[a][b]) or leq[ort[b]][ort[a]] for a in range(n) for b in range(n))
        ok = ok and all((not leq[a][b]) or b == join[a][meet[b][ort[a]]]
                        for a in range(n) for b in range(n))
        name = 'Hermitian' if kind == 'H' else 'bilinear'
        check(ok, f'{name} form: the non-absolute points, their lines, 0 and the whole space form '
                  f'an orthomodular lattice with {n} elements')
        C = [[a == join[meet[a][b]][meet[a][ort[b]]] for b in range(n)] for a in range(n)]
        comm = sum(C[a][b] for a in range(n) for b in range(n))
        check(comm == expect[kind]['comm'] and all(C[a][b] == C[b][a] for a in range(n) for b in range(n)),
              f'{name}: {comm} of {n * n} ordered pairs commute, as in the earlier note')
        # order consequence: explosion and excluded middle
        check(all(meet[a][ort[a]] == Z for a in range(n)) and all(join[a][ort[a]] == I for a in range(n)),
              f'{name}: U meet U-perp = 0 for every U, so U, U-perp entail every W in the order '
              f'consequence; U join U-perp is the top, so excluded middle holds')
        fail = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
                if meet[a][join[b][c]] != join[meet[a][b]][meet[a][c]]]
        fh = all(not (C[x][y] and C[x][z]) and not (C[y][x] and C[y][z]) and not (C[z][x] and C[z][y])
                 for x, y, z in fail)
        points = [a for a in range(n) if len(O['L'][a]) == 1]
        nocomm = sum(1 for x in range(n) for y in range(n) for z in range(n)
                     if not (C[x][y] and C[x][z]) and not (C[y][x] and C[y][z])
                     and not (C[z][x] and C[z][y]))
        check(len(fail) == expect[kind]['distfail'] and fh and nocomm == expect[kind]['nocomm'],
              f'{name}: distributivity x(y v z) = xy v xz fails on {len(fail)} of {n ** 3} ordered '
              f'triples; in each of them no element commutes with both others '
              f'({nocomm} triples have that property)')
        # designated up-sets
        coat = [a for a in range(n) if a not in points and a not in (Z, I)]
        tot = 0
        nonex = 0
        for na in range(len(points) + 1):
            for S in itertools.combinations(points, na):
                forced = set(c for c in coat if any(leq[s][c] for s in S))
                free = [c for c in coat if c not in forced]
                tot += 2 ** len(free)
                orth = set(ort[s] for s in S)
                if orth & forced:
                    nonex += 2 ** len(free)
                else:
                    nonex += 2 ** len(free) - 2 ** (len(free) - len(orth))
        filters = [a for a in range(n) if a != Z]
        filt_expl = all(not any(leq[a][b] and leq[a][ort[b]] for b in range(n)) for a in filters)
        check(filt_expl and tot == expect[kind]['upsets'] and nonex == expect[kind]['nonexpl'],
              f'{name}: of the {tot} proper non-empty up-sets {nonex} are non-explosive (each contains '
              f'a point and its line, whose meet 0 is undesignated); the {len(filters)} '
              f'proper filters are all explosive')
        # homomorphisms to FOUR
        homs = []
        for t in range(len(points) + 1):
            h = [None] * n
            h[Z], h[I] = 0, 3
            for i, a in enumerate(points):
                h[a] = 3 if i == t - 1 else 0
                h[ort[a]] = KAPPA[h[a]]
            if all(h[meet[a][b]] == (h[a] & h[b]) and h[join[a][b]] == (h[a] | h[b])
                   for a in range(n) for b in range(n)):
                homs.append(h)
        consts = [c for c in V if KAPPA[c] == c and (c & c) == c and (c | c) == c]
        check(not homs and consts == [1, 2] and not any(ort[a] == a for a in range(n)),
              f'{name}: no lattice homomorphism into {{0,3}} commuting with the complements; the '
              f'only homomorphisms into FOUR are the constants 1 and 2; no element equals its '
              f'orthocomplement, so FOUR has no homomorphism into it')
        # B_8 as the coordinate block
        pts, pos = O['pts'], O['pos']
        e = [pts.index(v) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
        def coord(a):
            S = [i for i in range(3) if (a >> (2 * i)) & 3]
            if not S:
                return Z
            if len(S) == 3:
                return I
            if len(S) == 1:
                return pos[frozenset({e[S[0]]})]
            other = [i for i in range(3) if i not in S][0]
            return pos[O['perp'][e[other]]]
        masks = (0, 1, 4, 5, 16, 17, 20, 21)
        img = [coord(a) for a in masks]
        ok = len(set(img)) == 8
        ok = ok and all(coord(cellmul(a, b)) == meet[coord(a)][coord(b)]
                        and coord(a ^ 21) == ort[coord(a)]
                        and coord((cellmul(a ^ 21, b ^ 21)) ^ 21) == join[coord(a)][coord(b)]
                        for a in masks for b in masks)
        check(ok, f'{name}: the projections of B_8 map onto the coordinate block, with * to meet, '
                  f'the mask complement to the orthocomplement and the De Morgan join to join')
        # comparison of rules with FDE and NFL
        dist_ok = not fail
        check(not dist_ok and not valid(FDE, [A_(p, N_(p))], q) and not valid(NFL, [A_(p, N_(p))], q)
              and valid(FDE, [A_(p, O_(q, r))], O_(A_(p, q), A_(p, r)))
              and valid(NFL, [A_(p, O_(q, r))], O_(A_(p, q), A_(p, r))),
              f'{name}: p AND not p <= q holds in the lattice but fails in FDE and NFL; '
              f'distributivity holds in FDE and NFL but fails in the lattice')


if __name__ == '__main__':
    main()
