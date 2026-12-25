#!/usr/bin/env python3
"""Certificate: three-terminal sign expansion and the bounds on q (appendix D.8.2, OMEGA Unification).

Setting (appendix D.8.2).  Twelve native rays = three Klein cosets of four rays.  A finite multigraph
carries one ray per vertex; every edge has radial-cone weights x >= y >= z >= 0, x + z >= 2y for
(same ray, different coset, same coset different ray); no vertex weights.  Three distinct terminals.
q = P(the three terminals are pairwise orthogonal) = P(same coset, three distinct rays).
T-expansion of the book: a, b, t = P(three terminals in one coset and in 1, 2, 3 T-components).

Statements checked.
 (L)  Lemma (three-terminal sign expansion).  Fix the third coset; let W(s,l) be the total weight with
      the terminals on the rays (s,l) of the two active cosets (s = sides, l = labels in F_2^2).  Then
      W(s,l) = sum_{S in {0,UV,UW,VW}} (-1)^{sum_{t in S} s_t} F_S(l), and every F_S is a nonnegative
      combination of the patterns
          1[xi in K] 1[zeta in K] (-1)^{sum_{t in S} Q(l_t) + Phi(xi,zeta)},   Q(l) = l1 + l2 + l1 l2 over F_2,
      xi, zeta in F_2^3 the first and second label coordinates of the three terminals,
      K a subspace of F_2^3 containing (1,1,1), Phi alternating on K with Phi(u,1) = sum_{t in S} u_t.
      Exactly six patterns per S; each depends only on which terminal labels coincide.
 (*)  w_E - w_F(UV) - w_F(UW) + w_F(VW) - 2 w_G(VW) + 2 w_H(VW) >= 0   and
      w_O - w_F(UW) + w_G(UW) - w_H(UW) >= 0  for every graph and every naming U,V,W of the terminals
      (w_X = probability of one fixed ordered ray triple of class X; F: a pair on one ray, third on
      another ray of that coset; G: a pair on one ray, third in another coset; H: a pair on two rays of
      one coset, third in another coset; O: three rays of one coset; E: all equal).
 (G)  General form, any graph: 2b <= c <= 12a + 2b, c = P(exactly two terminals share a coset and are
      T-connected).  With the three prescribed tables (3a + b + c = 3/25):
      125a + 25b >= 1 and a + b <= 1/25; with the book's fourth and third constraints
      q <= 91/2000 - (17/60) b  and  q >= 2/75 + a/12.
 (V)  Vertex enumeration in (a,b,q): book constraints alone give [1/60, 167/3600]; adding only
      125a+25b >= 1 gives [1/60, 91/2000] with unique top vertex (1/125, 0, 91/2000); adding only
      a+b <= 1/25 gives [2/75, 167/3600] with unique bottom vertex (0, 1/25, 2/75); adding both (or all 36
      pattern-cone inequalities) gives [2/75, 91/2000] with the same unique top vertex, which satisfies
      every pattern-cone inequality and the two further book constraints.
 (W)  Two finite graphs reproduce the three tables (unique solution in the stated box, Krawczyk test
      in exact rational arithmetic) with 0.0387704091 < q < 0.0387704093 (6 vertices) and
      0.0388555174 < q < 0.0388555177 (7 vertices).

Run from the repository root (Python 3 standard library only, one thread, about twenty seconds):
    python3 experiments/ch39-omega-research/replay/radial-cone-three-terminal-bounds-certificate.py
Prints one [ok]/[FAIL] line per check; the last line is RESULT: as stated or RESULT: FAILED (exit 1).
"""
import itertools, random, sys
from fractions import Fraction as Fr

FAILS = []
def check(name, cond):
    print(('[ok] ' if cond else '[FAIL] ') + name, flush=True)
    if not cond:
        FAILS.append(name)

def part(title, fn):
    try:
        fn()
    except Exception as exc:          # a crash is a failed check, never a silent pass
        check('%s raised %s: %s' % (title, type(exc).__name__, exc), False)

# =============================================================================== model
RAYS = [(c, a) for c in range(3) for a in range(4)]          # coset c, label a ~ (a&1, a>>1) in F_2^2
def rel(r, s):
    """0 same ray, 1 different coset, 2 same coset different ray"""
    if r == s: return 0
    return 1 if r[0] != s[0] else 2

def orbit_key(tr):
    return (rel(tr[0], tr[1]), rel(tr[0], tr[2]), rel(tr[1], tr[2]))
REPS, SIZE = {}, {}
for _tr in itertools.product(RAYS, repeat=3):
    _k = orbit_key(_tr); REPS.setdefault(_k, _tr); SIZE[_k] = SIZE.get(_k, 0) + 1
ORBITS = sorted(REPS)
SAME_RAY, SAME_COSET, OTHER = 0, 2, 1

def part_model():
    # integer quaternion representatives 2e_0..2e_3 and (1, e1, e2, e3); cosets: axes, and sign product +-1
    vecs = {}
    for i in range(4):
        v = [0] * 4; v[i] = 2; vecs[(0, i)] = tuple(v)
    for s in itertools.product((1, -1), repeat=3):
        c = 1 if s[0] * s[1] * s[2] == 1 else 2
        k = sum(1 for (cc, _) in vecs if cc == c)
        vecs[(c, k)] = (1,) + s
    ok = len(vecs) == 12 and all(sum(x * x for x in v) == 4 for v in vecs.values())
    want = {0: 4, 1: 2, 2: 0}
    ok &= all(abs(sum(x * y for x, y in zip(vecs[r], vecs[s]))) == want[rel(r, s)] for r in RAYS for s in RAYS)
    check('12 integer representatives (norm^2 4): |inner product| = 4, 2, 0 exactly for same ray, '
          'different coset, same coset different ray (the relation used below)', ok)
    sizes = sorted(SIZE.values())
    check('terminal triples fall into 12 classes of sizes 12, 36x3, 72, 96x3, 288x3, 384',
          len(ORBITS) == 12 and sizes == sorted([12, 36, 36, 36, 72, 96, 96, 96, 288, 288, 288, 384]))

# =============================================================================== (L) pattern table
def bits(a): return (a & 1, (a >> 1) & 1)
def Qf(a):
    p, q = bits(a); return (p + q + p * q) & 1
EVEN_S = [(), (0, 1), (0, 2), (1, 2)]
LABELS3 = list(itertools.product(range(4), repeat=3))
ONE = (1, 1, 1)
def eq_class(l):
    U, V, W = l
    if U == V == W: return 'e'
    if V == W: return 'u'
    if U == W: return 'v'
    if U == V: return 'w'
    return 'd'
CLS = ['e', 'u', 'v', 'w', 'd']           # all equal, only V=W, only U=W, only U=V, all distinct
CLASS_REP = {'e': (0, 0, 0), 'u': (1, 0, 0), 'v': (0, 1, 0), 'w': (0, 0, 1), 'd': (0, 1, 2)}

def subspaces_with_one():
    vecs = list(itertools.product((0, 1), repeat=3)); subs = set()
    for k in range(4):
        for gens in itertools.combinations(vecs, k):
            span = {(0, 0, 0)}
            for g in gens:
                span |= {tuple(x ^ y for x, y in zip(s, g)) for s in span}
            if ONE in span: subs.add(frozenset(span))
    return subs
def alt_forms():
    return [((0, f01, f02), (f01, 0, f12), (f02, f12, 0)) for f01, f02, f12 in itertools.product((0, 1), repeat=3)]
def bil(M, u, v):
    s = 0
    for i in range(3):
        for j in range(3):
            s ^= M[i][j] & u[i] & v[j]
    return s
def pattern(K, M, S):
    out = []
    for l in LABELS3:
        p = tuple(bits(x)[0] for x in l); q = tuple(bits(x)[1] for x in l)
        if p in K and q in K:
            out.append(-1 if (sum(Qf(l[t]) for t in S) + bil(M, p, q)) & 1 else 1)
        else:
            out.append(0)
    return tuple(out)
PATTERNS = {}
def part_patterns():
    subs = subspaces_with_one()
    check('subspaces of F_2^3 containing (1,1,1): one of dim 1, three of dim 2, one of dim 3',
          sorted(len(s) for s in subs) == [2, 4, 4, 4, 8])
    for S in EVEN_S:
        pats = set()
        for K in subs:
            for M in alt_forms():
                if all(bil(M, u, ONE) == (sum(u[t] for t in S) & 1) for u in K):
                    pats.add(pattern(K, M, S))
        PATTERNS[S] = pats
        dep = all(len({v for l, v in zip(LABELS3, P) if eq_class(l) == c}) == 1 for P in pats for c in CLS)
        check('S=%s: exactly 6 distinct patterns, each a function of the label-equality class only'
              % (''.join('UVW'[t] for t in S) or '{}'), len(pats) == 6 and dep)
    # the explicit lists used in the text (U, V, W = A, B, C)
    Hs = lambda u, v: 1 if u == v else -1
    dist = lambda l: len(set(l)) == 3
    list_uv = [lambda l: int(l[0] == l[1] == l[2]), lambda l: int(l[0] == l[1]),
               lambda l: int(l[1] == l[2]) * Hs(l[0], l[1]), lambda l: int(l[0] == l[2]) * Hs(l[0], l[1]),
               lambda l: Hs(l[0], l[1]), lambda l: Hs(l[0], l[1]) * (-1 if dist(l) else 1)]
    list_0 = [lambda l: int(l[0] == l[1] == l[2]), lambda l: int(l[1] == l[2]), lambda l: int(l[0] == l[2]),
              lambda l: int(l[0] == l[1]), lambda l: 1, lambda l: -1 if dist(l) else 1]
    check('S=UV: the six functions are 1[all equal], 1[lU=lV], 1[lV=lW]H(lU,lV), 1[lU=lW]H(lU,lV), H(lU,lV) '
          'and H(lU,lV) with the sign flipped where the labels are pairwise distinct',
          {tuple(f(l) for l in LABELS3) for f in list_uv} == PATTERNS[(0, 1)])
    check('S={}: the six functions are 1[all equal], 1[lV=lW], 1[lU=lW], 1[lU=lV], 1 and -1 exactly where pairwise distinct',
          {tuple(f(l) for l in LABELS3) for f in list_0} == PATTERNS[()])
    # the two functionals on S = UV patterns, as vectors over (e,u,v,w,d)
    idx = {l: k for k, l in enumerate(LABELS3)}
    pv = [tuple(P[idx[CLASS_REP[c]]] for c in CLS) for P in PATTERNS[(0, 1)]]
    Lstar = (1, 1, -1, -1, 0)              # f(all eq) - f(U=V) - f(U=W) + f(V=W)
    Lcomp = (0, 0, -1, 0, 1)               # -f(U=W) + f(all distinct)
    vs = sorted(sum(a * b for a, b in zip(Lstar, P)) for P in pv)
    vc = sorted(sum(a * b for a, b in zip(Lcomp, P)) for P in pv)
    check('S=UV: functional f(eq)-f(U=V)-f(U=W)+f(V=W) takes the values {2,1,0,0,0,0} on the six patterns', vs == [0, 0, 0, 0, 1, 2])
    check('S=UV: functional -f(U=W)+f(all distinct) takes the values {2,1,0,0,0,0} on the six patterns', vc == [0, 0, 0, 0, 1, 2])

# read-out F_S(k) = 1/4 sum_{s_W=0} (-1)^{s.1_S} W(s,k) and the physical form of a functional
ROLE = {}   # role names relative to (U,V,W)
def role_name(k):
    r = (rel_k := k)
    m = {(0, 0, 0): 'E', (0, 2, 2): 'F_UV', (2, 0, 2): 'F_UW', (2, 2, 0): 'F_VW', (2, 2, 2): 'O',
         (0, 1, 1): 'G_UV', (1, 0, 1): 'G_UW', (1, 1, 0): 'G_VW', (2, 1, 1): 'H_UV', (1, 2, 1): 'H_UW',
         (1, 1, 2): 'H_VW', (1, 1, 1): 'K'}
    return m[r]
def physical(L, S):
    tot = {}
    for c, Lc in zip(CLS, L):
        if Lc == 0: continue
        lab = CLASS_REP[c]
        for s0, s1 in itertools.product((0, 1), repeat=2):
            sv = (s0, s1, 0)
            sign = (-1) ** sum(sv[t] for t in S)
            nm = role_name(orbit_key(tuple((sv[t], lab[t]) for t in range(3))))
            tot[nm] = tot.get(nm, Fr(0)) + Fr(sign * Lc, 4)
    return {k: v for k, v in tot.items() if v != 0}
STAR = {'E': 1, 'F_UV': -1, 'F_UW': -1, 'F_VW': 1, 'G_VW': -2, 'H_VW': 2}
COMP = {'O': 1, 'F_UW': -1, 'G_UW': 1, 'H_UW': -1}
def part_readout():
    ps = physical((1, 1, -1, -1, 0), (0, 1)); pc = physical((0, 0, -1, 0, 1), (0, 1))
    check('read-out: 4 x [f(eq)-f(U=V)-f(U=W)+f(V=W)](F_UV) = w_E - w_F(UV) - w_F(UW) + w_F(VW) - 2w_G(VW) + 2w_H(VW)',
          {k: 4 * v for k, v in ps.items()} == STAR)
    check('read-out: 4 x [-f(U=W)+f(distinct)](F_UV) = w_O - w_F(UW) + w_G(UW) - w_H(UW)',
          {k: 4 * v for k, v in pc.items()} == COMP)

# =============================================================================== (L) explicit expansion
def f2_rank(rows, ncols):
    rows = [list(r) for r in rows]; rank = 0
    for c in range(ncols):
        piv = next((i for i in range(rank, len(rows)) if rows[i][c]), None)
        if piv is None: continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for i in range(len(rows)):
            if i != rank and rows[i][c]:
                rows[i] = [u ^ v for u, v in zip(rows[i], rows[rank])]
        rank += 1
    return rank
def f2_solve(M, rhs, m):
    for r in itertools.product((0, 1), repeat=m):
        if all((sum(M[i][j] & r[j] for j in range(m)) & 1) == rhs[i] for i in range(m)):
            return r
    return None
MEMO = {}
def term_structure(S, ctr, T, m, N):
    """label sum of one expansion term: (pattern values on LABELS3, |ker N_II|, structure ok)"""
    NTT = [row[:T] for row in N[:T]]; NTI = [row[T:] for row in N[:T]]
    NIT = [row[:T] for row in N[T:]]; NII = [row[T:] for row in N[T:]]
    ker = 2 ** (m - (f2_rank(NII, m) if m else 0))
    KT = {}
    for u in itertools.product((0, 1), repeat=T):
        rhs = [sum(NIT[i][j] & u[j] for j in range(T)) & 1 for i in range(m)]
        r = f2_solve(NII, rhs, m) if m else ()
        if r is not None: KT[u] = r
    def phi(u, v):
        s = 0
        for i in range(T):
            for j in range(T): s ^= u[i] & NTT[i][j] & v[j]
            for j in range(m): s ^= u[i] & NTI[i][j] & KT[v][j]
        return s
    K = {tuple(u[ctr[t]] for t in range(3)): u for u in KT}
    ok = ONE in K
    Ph = {(k1, k2): phi(K[k1], K[k2]) for k1 in K for k2 in K} if ok else {}
    if ok:
        for k1 in K:
            ok &= Ph[(k1, k1)] == 0 and Ph[(k1, ONE)] == (sum(k1[t] for t in S) & 1)
            for k2 in K:
                s12 = tuple(x ^ y for x, y in zip(k1, k2))
                ok &= Ph[(k1, k2)] == Ph[(k2, k1)] and s12 in K
                if s12 in K:
                    ok &= all(Ph[(s12, k3)] == Ph[(k1, k3)] ^ Ph[(k2, k3)] for k3 in K)
    vals = []
    for l in LABELS3:
        p = tuple(bits(x)[0] for x in l); q = tuple(bits(x)[1] for x in l)
        if ok and p in K and q in K:
            vals.append(-1 if (sum(Qf(l[t]) for t in S) + Ph[(p, q)]) & 1 else 1)
        else:
            vals.append(0)
    return tuple(vals), ker, ok

def expansion_F(n, edges, cthird):
    """F_S via the term-by-term expansion; returns (F, stats)."""
    F = {S: [Fr(0)] * 64 for S in EVEN_S}
    st = {'terms': 0, 'struct': 0, 'pattern': 0, 'negcoef': 0, 'shared': 0, 'inner': 0}
    internal = list(range(3, n))
    for cfg in itertools.product([None, 0, 1, 2, 3], repeat=len(internal)):
        third = {v: a for v, a in zip(internal, cfg) if a is not None}
        active = [v for v in range(n) if v not in third]
        act_int = [v for v in active if v >= 3]
        const = Fr(1); act_edges = []
        for (i, j, e) in edges:
            if i in third and j in third:
                const *= e[rel((cthird, third[i]), (cthird, third[j]))]
            elif i in third or j in third:
                const *= e[1]                                   # y: an active vertex meets the third coset
            else:
                act_edges.append((i, j, e))
        if const == 0: continue
        atoms = []
        for (i, j, (x, y, z)) in act_edges:
            cand = [(0, Fr(z + y, 2)), (1, Fr(x - z, 2)), (2, Fr(y - z, 2)), (3, Fr(x + z - 2 * y, 2))]
            st['negcoef'] += sum(1 for _, c in cand if c < 0)
            atoms.append([kc for kc in cand if kc[1] != 0])
        for choice in itertools.product(*atoms):
            par = {v: 0 for v in active}
            for (i, j, _), (k, _) in zip(act_edges, choice):
                if k >= 2: par[i] ^= 1; par[j] ^= 1
            if any(par[v] for v in act_int): continue
            S = tuple(t for t in range(3) if par[t])
            coef = const
            for _, c in choice: coef *= c
            parent = {v: v for v in active}
            def find(v):
                while parent[v] != v:
                    parent[v] = parent[parent[v]]; v = parent[v]
                return v
            for (i, j, _), (k, _) in zip(act_edges, choice):
                if k in (1, 3):
                    a_, b_ = find(i), find(j)
                    if a_ != b_: parent[a_] = b_
            tcl = []
            for t in range(3):
                if find(t) not in tcl: tcl.append(find(t))
            icl = sorted({find(v) for v in active} - set(tcl))
            ix = {r: k for k, r in enumerate(tcl + icl)}
            N = [[0] * len(ix) for _ in ix]
            for (i, j, _), (k, _) in zip(act_edges, choice):
                if k == 2:
                    a_, b_ = ix[find(i)], ix[find(j)]
                    if a_ != b_: N[a_][b_] ^= 1; N[b_][a_] ^= 1
            ctr = tuple(tcl.index(find(t)) for t in range(3))
            key = (S, ctr, len(tcl), len(icl), tuple(map(tuple, N)))
            if key not in MEMO:
                MEMO[key] = term_structure(S, ctr, len(tcl), len(icl), N)
            vals, ker, ok = MEMO[key]
            st['terms'] += 1
            st['shared'] += len(tcl) < 3
            st['inner'] += len(icl) > 0
            st['struct'] += 0 if ok else 1
            st['pattern'] += 0 if vals in PATTERNS[S] else 1
            mult = coef * 2 ** len(act_int) * 2 ** len(icl) * ker
            for li, v in enumerate(vals):
                if v: F[S][li] += mult * v
    return F, st

def brute_Z(n, edges, tr):
    tot = 0
    for conf in itertools.product(RAYS, repeat=n - 3):
        ray = list(tr) + list(conf); w = 1
        for (i, j, e) in edges:
            w *= e[rel(ray[i], ray[j])]
            if w == 0: break
        tot += w
    return tot

def brute_F(n, edges, cp, cm):
    Z = {(s, li): brute_Z(n, edges, tuple(((cp if s[t] == 0 else cm), l[t]) for t in range(3)))
         for s in itertools.product((0, 1), repeat=3) for li, l in enumerate(LABELS3)}
    return {v: [Fr(sum((-1) ** sum(x & y for x, y in zip(s, v)) * Z[(s, li)]
                       for s in itertools.product((0, 1), repeat=3)), 8) for li in range(64)]
            for v in itertools.product((0, 1), repeat=3)}

def cone(rng, kind):
    if kind == 'gen':
        z = rng.randint(1, 4); y = rng.randint(z + 1, z + 4); x = rng.randint(2 * y - z + 1, 2 * y - z + 6)
    elif kind == 'z0':
        z = 0; y = rng.randint(1, 4); x = rng.randint(2 * y, 2 * y + 4)
    elif kind == 'flat':
        z = rng.randint(0, 3); y = rng.randint(max(z, 1), z + 3); x = 2 * y - z
    elif kind == 'yz':
        z = rng.randint(1, 3); y = z; x = rng.randint(y, y + 5)
    elif kind == 'const':
        x = y = z = rng.randint(1, 3)
    else:                                   # 'deg': forced equality
        y = z = 0; x = rng.randint(1, 3)
    assert x >= y >= z >= 0 and x + z >= 2 * y and x > 0
    return (x, y, z)
KINDS = ['gen'] * 6 + ['z0', 'flat', 'yz'] * 2 + ['const', 'deg']

def rand_graph(rng, n, extra, loops=True):
    """connected random multigraph on n vertices (terminals 0,1,2), integer cone weights, boundary cases."""
    order = list(range(n)); rng.shuffle(order); edges = []
    for k in range(1, n):
        i, j = order[k], order[rng.randrange(k)]
        edges.append((min(i, j), max(i, j), cone(rng, rng.choice(KINDS))))
    for _ in range(extra):
        i, j = rng.randrange(n), rng.randrange(n)
        if i == j and not loops: continue
        edges.append((min(i, j), max(i, j), cone(rng, rng.choice(KINDS))))
    return edges

def part_lemma():
    rng = random.Random(20261223)
    fixed = [  # hand-picked: multi-edges, a loop, every boundary type, terminals joined directly
        (4, [(0, 1, (5, 2, 0)), (0, 1, (3, 2, 1)), (1, 2, (4, 2, 0)), (2, 3, (3, 2, 2)), (0, 3, (7, 3, 1)), (3, 3, (2, 1, 1))]),
        (5, [(0, 3, (2, 1, 0)), (1, 3, (4, 2, 0)), (2, 4, (2, 1, 0)), (3, 4, (6, 2, 1)), (0, 4, (2, 2, 2)), (1, 2, (3, 1, 1))]),
        (5, [(0, 3, (9, 4, 1)), (1, 4, (5, 2, 2)), (2, 3, (3, 0, 0)), (3, 4, (8, 3, 0)), (0, 1, (4, 3, 2))]),
    ]
    graphs = fixed + [(n, rand_graph(rng, n, rng.randint(1, 7 - (n - 1)))) for n in [3, 4, 4, 5, 5, 5] * 6]
    ok_odd = ok_match = True; tot = {'terms': 0, 'struct': 0, 'pattern': 0, 'negcoef': 0, 'shared': 0, 'inner': 0}
    for (n, edges) in graphs:
        for (cp, cm, c3) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
            Fb = brute_F(n, edges, cp, cm)
            Fe, st = expansion_F(n, edges, c3)
            for k in tot: tot[k] += st[k]
            ok_odd &= all(all(v == 0 for v in Fb[s]) for s in Fb if sum(s) % 2)
            ok_match &= all(Fb[tuple(1 if t in S else 0 for t in range(3))] == Fe[S] for S in EVEN_S)
    ng = len(graphs)
    check('Lemma on %d graphs (3-5 vertices) x 3 choices of the third coset: odd-S components of W vanish' % ng, ok_odd)
    check('Lemma: the term-by-term expansion reproduces the brute-force F_S exactly (%d terms; %d with two terminals '
          'in one cluster, %d with internal clusters)' % (tot['terms'], tot['shared'], tot['inner']), ok_match and tot['shared'] > 0 and tot['inner'] > 0)
    check('Lemma: every atom coefficient (z+y, x-z, y-z, x+z-2y)/2 is >= 0', tot['negcoef'] == 0)
    check('Lemma: every term has K containing (1,1,1), Phi bilinear symmetric alternating on K, Phi(u,1)=sum_S u_t',
          tot['struct'] == 0)
    check('Lemma: every term is a positive multiple of one of the six patterns of its S', tot['pattern'] == 0)

# =============================================================================== (*) and (G) on random graphs
def orbit_weights(n, edges):
    return {k: brute_Z(n, edges, REPS[k]) for k in ORBITS}
ROLE_REP = {'E': ((0, 0), (0, 0), (0, 0)), 'F_UV': ((0, 0), (0, 0), (0, 1)), 'F_UW': ((0, 0), (0, 1), (0, 0)),
            'F_VW': ((0, 1), (0, 0), (0, 0)), 'G_VW': ((1, 0), (0, 0), (0, 0)), 'H_VW': ((1, 0), (0, 0), (0, 1)),
            'G_UW': ((0, 0), (1, 0), (0, 0)), 'H_UW': ((0, 0), (1, 0), (0, 1)), 'O': ((0, 0), (0, 1), (0, 2))}
def form_value(W, perm, form):
    tot = 0
    for nm, c in form.items():
        ray = [None] * 3
        for role, t in enumerate(perm): ray[t] = ROLE_REP[nm][role]
        tot += c * W[orbit_key(ray)]
    return tot

def t_expansion(n, edges):
    """exact unnormalized masses of the T-expansion: Z, a, b, t, per-pair connectivity, c-type events"""
    out = {'Z': 0, 'a': 0, 'b': 0, 't': 0, 'c': 0, 'conn': [0, 0, 0]}
    E = len(edges); pairs = [(0, 1), (0, 2), (1, 2)]
    for mask in range(1 << E):
        wT = 1; parent = list(range(n))
        def find(v):
            while parent[v] != v:
                parent[v] = parent[parent[v]]; v = parent[v]
            return v
        for k in range(E):
            if mask >> k & 1:
                i, j, (x, y, z) = edges[k]; wT *= x - z
                a_, b_ = find(i), find(j)
                if a_ != b_: parent[a_] = b_
        if wT == 0: continue
        roots = sorted({find(v) for v in range(n)}); ci = {r: k for k, r in enumerate(roots)}
        comp = [ci[find(v)] for v in range(n)]
        rest = [(comp[i], comp[j], y, z) for k, (i, j, (x, y, z)) in enumerate(edges) if not mask >> k & 1]
        for cos in itertools.product(range(3), repeat=len(roots)):
            w = wT * 4 ** len(roots)
            for (u, v, y, z) in rest:
                w *= z if cos[u] == cos[v] else y
                if w == 0: break
            if w == 0: continue
            out['Z'] += w
            tc = [cos[comp[t]] for t in range(3)]; tk = [comp[t] for t in range(3)]
            if tc[0] == tc[1] == tc[2]:
                out['abt'[len(set(tk)) - 1]] += w
            for k, (u, v) in enumerate(pairs):
                if tk[u] == tk[v]:
                    out['conn'][k] += w
                    if tc[3 - u - v] != tc[u]: out['c'] += w
    return out

def class_mass(W, Z, pred):
    return Fr(sum(SIZE[k] * W[k] for k in ORBITS if pred(k)), Z)

def part_star():
    rng = random.Random(7)
    nchk = npos = 0; neg = 0; minpos = None
    for g in range(360):
        n = rng.choice([3, 4, 5, 6, 6, 6])
        edges = rand_graph(rng, n, rng.randint(0, 5))
        W = orbit_weights(n, edges); Z = sum(SIZE[k] * W[k] for k in ORBITS)
        for perm in itertools.permutations(range(3)):
            for form in (STAR, COMP):
                v = Fr(form_value(W, perm, form), Z); nchk += 1
                if v < 0: neg += 1
                elif v > 0:
                    npos += 1; minpos = v if minpos is None else min(minpos, v)
    check('(*) and companion on 360 random graphs (3-6 vertices, multi-edges, loops, boundary weights) '
          'x 6 namings: %d exact values, %d negative (%d positive, smallest positive %.2e)' % (nchk, neg, npos, float(minpos)), neg == 0)

def part_general():
    rng = random.Random(11)
    n_ok = n_tot = 0
    for g in range(150):
        n = rng.choice([3, 4, 5, 5, 6])
        edges = rand_graph(rng, n, rng.randint(0, 2))
        if len(edges) > 7: continue
        W = orbit_weights(n, edges); Z = sum(SIZE[k] * W[k] for k in ORBITS)
        T = t_expansion(n, edges)
        a, b, t, c = (Fr(T[k], Z) for k in 'abtc')
        p1 = class_mass(W, Z, lambda k: k == (0, 0, 0))
        p2 = class_mass(W, Z, lambda k: sorted(k) == [0, 2, 2])
        q = class_mass(W, Z, lambda k: k == (2, 2, 2))
        ok = T['Z'] == Z and p1 == a + b / 4 + t / 16 and p2 == 3 * b / 4 + 9 * t / 16 and q == 3 * t / 8
        for k in range(3):
            m0 = class_mass(W, Z, lambda o: o[k] == 0); m2 = class_mass(W, Z, lambda o: o[k] == 2)
            ok &= Fr(T['conn'][k], Z) == m0 - m2 / 3
        ok &= sum(Fr(x, Z) for x in T['conn']) == 3 * a + b + c
        ok &= 2 * b <= c <= 12 * a + 2 * b
        # symmetrized (*) equals (45a + 9b - 9 cbar)/432 and the companion (9 cbar - 9a - 9b)/864
        cbar = (3 * a + b + c) / 3
        s_star = sum(Fr(form_value(W, pm, STAR), Z) for pm in itertools.permutations(range(3))) / 6
        s_comp = sum(Fr(form_value(W, pm, COMP), Z) for pm in itertools.permutations(range(3))) / 6
        ok &= s_star == (45 * a + 9 * b - 9 * cbar) / 432 and s_comp == (9 * cbar - 9 * a - 9 * b) / 864
        n_tot += 1; n_ok += ok
    check('T-expansion on %d random graphs (<= 7 edges): p1 = a+b/4+t/16, p2 = 3b/4+9t/16, q = 3t/8, '
          'P(pair T-connected) = P(same ray) - P(same coset, other ray)/3, sym(*) = (45a+9b-9cbar)/432, '
          'sym(companion) = 9(cbar-a-b)/864, and 2b <= c <= 12a+2b' % n_tot, n_ok == n_tot and n_tot >= 100)

def part_stars():
    for (arm, qq, bb, margin) in [((30, 9, 6), Fr(129, 4000), Fr(3, 125), Fr(3, 5)), ((26, 11, 2), Fr(457, 12000), Fr(1, 125), Fr(1, 5))]:
        edges = [(0, 3, arm), (1, 3, arm), (2, 3, arm)]
        W = orbit_weights(4, edges); Z = sum(SIZE[k] * W[k] for k in ORBITS)
        T = t_expansion(4, edges)
        a, b = Fr(T['a'], Z), Fr(T['b'], Z)
        tab = all(class_mass(W, Z, lambda o: o[k] == 0) == Fr(23, 200) and class_mass(W, Z, lambda o: o[k] == 2) == Fr(9, 40) for k in range(3))
        q = class_mass(W, Z, lambda k: k == (2, 2, 2))
        check('star %s: three tables P/12, q = %s, a = 1/125, b = %s, 125a+25b-1 = %s, q <= 91/2000 - 17b/60'
              % (arm, qq, bb, margin), tab and q == qq and a == Fr(1, 125) and b == bb and 125 * a + 25 * b - 1 == margin
              and q <= Fr(91, 2000) - Fr(17, 60) * b)

# =============================================================================== (G),(V) algebra in (a,b,q)
class Lin:
    def __init__(s, c0=0, a=0, b=0, q=0): s.v = (Fr(c0), Fr(a), Fr(b), Fr(q))
    def __add__(s, o):
        o = o if isinstance(o, Lin) else Lin(o); return Lin(*[x + y for x, y in zip(s.v, o.v)])
    __radd__ = __add__
    def __neg__(s): return Lin(*[-x for x in s.v])
    def __sub__(s, o): return s + (-(o if isinstance(o, Lin) else Lin(o)))
    def __rsub__(s, o): return Lin(o) - s
    def __mul__(s, k): return Lin(*[x * Fr(k) for x in s.v])
    __rmul__ = __mul__
    def __truediv__(s, k): return Lin(*[x / Fr(k) for x in s.v])
    def __eq__(s, o): return s.v == (o if isinstance(o, Lin) else Lin(o)).v
    def __hash__(s): return hash(s.v)
    def __call__(s, a, b, q): return s.v[0] + s.v[1] * a + s.v[2] * b + s.v[3] * q
def pos_multiple(f, g):
    r = set()
    for x, y in zip(f.v, g.v):
        if y == 0:
            if x != 0: return False
        else: r.add(x / y)
    return len(r) == 1 and r.pop() > 0

def part_algebra():
    a, b, q = Lin(a=1), Lin(b=1), Lin(q=1)
    t = q * Fr(8, 3)                                          # book: q = 3t/8
    p1 = a + b / 4 + t / 16; p2 = b * Fr(3, 4) + t * Fr(9, 16); p4 = q
    p3 = Fr(69, 200) - 3 * p1 - p2; p5 = Fr(27, 40) - 2 * p2 - 3 * q; p6 = 1 - (p1 + p2 + p3 + p4 + p5)
    P = [p1, p2, p3, p4, p5, p6]
    wE, wF, wO, wG, wH, wK = p1 / 12, p2 / 108, p4 / 72, p3 / 288, p5 / 864, p6 / 384
    SYM = {'E': wE, 'F': wF, 'O': wO, 'G': wG, 'H': wH, 'K': wK}
    sym = lambda form: sum((SYM[nm[0]] * c for nm, c in form.items()), Lin(0))
    NEW, CMP = Lin(-1, 125, 25, 0), Lin(1, -25, -25, 0)
    B1, B2, B3, B4 = Lin(69, -600, -700, -1200), Lin(-69, 3000, 1100, 1200), Lin(-12, 75, 100, 300), Lin(57, -300, -400, -1200)
    check('averaging (*) over the 6 namings: (36p1 - 4p2 - 3p3 + p5)/432', sym(STAR) == (36 * p1 - 4 * p2 - 3 * p3 + p5) / 432)
    check('with the book formulas: 36p1 - 4p2 - 3p3 + p5 = 45a + 9b - 9/25 (q cancels), i.e. 125a + 25b >= 1',
          36 * p1 - 4 * p2 - 3 * p3 + p5 == Lin(Fr(-9, 25), 45, 9, 0) and pos_multiple(sym(STAR), NEW))
    check('averaging the companion: (9/25 - 9a - 9b)/864, i.e. a + b <= 1/25', sym(COMP) == Lin(Fr(9, 25), -9, -9, 0) / 864)
    X, Y, Zt, d = p1 / 12, p3 / 288, p2 / 108, 4 * (p6 / 384 - p5 / 864)
    check('book constraints from their definitions: Y-Z, X+Z-2Y, d, 1/1600-d are positive multiples of the printed four',
          pos_multiple(Y - Zt, B1) and pos_multiple(X + Zt - 2 * Y, B2) and pos_multiple(d, B3) and pos_multiple(Fr(1, 1600) - d, B4))
    check('57-300a-400b-1200q + (12/5)(125a+25b-1) = 1200(91/2000 - 17b/60 - q)', B4 + Fr(12, 5) * NEW == 1200 * (Fr(91, 2000) - b * Fr(17, 60) - q))
    check('-12+75a+100b+300q + 4(1-25a-25b) = 300(q - 2/75 - a/12)', B3 + 4 * CMP == 300 * (q - Fr(2, 75) - a / 12))
    check('the book combinations: 7(-12+...)+(69-...) = 900(q-1/60-a/12); 10(57-...)+(-69+...) = 10800(167/3600-29b/108-q)',
          7 * B3 + B1 == 900 * (q - Fr(1, 60) - a / 12) and 10 * B4 + B2 == 10800 * (Fr(167, 3600) - b * Fr(29, 108) - q))

    def det3(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    def vertices(cons):
        vs = set()
        for c3 in itertools.combinations(cons, 3):
            M = [list(c.v[1:]) for c in c3]; rhs = [-c.v[0] for c in c3]; D = det3(M)
            if D == 0: continue
            sol = []
            for k in range(3):
                Mk = [row[:] for row in M]
                for i in range(3): Mk[i][k] = rhs[i]
                sol.append(det3(Mk) / D)
            if all(c(*sol) >= 0 for c in cons): vs.add(tuple(sol))
        return sorted(vs, key=lambda v: v[2])
    base = [B1, B2, B3, B4, a, b, q] + P
    V0 = vertices(base)
    check('vertex enumeration, book constraints + nonnegativity: q in [1/60, 167/3600], top vertex (1/225, 0, 167/3600)',
          V0[0][2] == Fr(1, 60) and V0[-1][2] == Fr(167, 3600) and [v for v in V0 if v[2] == V0[-1][2]] == [(Fr(1, 225), 0, Fr(167, 3600))])
    V1 = vertices(base + [NEW, CMP])
    check('adding 125a+25b >= 1 and a+b <= 1/25: q in [2/75, 91/2000], unique top vertex (a,b,q) = (1/125, 0, 91/2000)',
          V1[0][2] == Fr(2, 75) and V1[-1][2] == Fr(91, 2000) and [v for v in V1 if v[2] == V1[-1][2]] == [(Fr(1, 125), 0, Fr(91, 2000))])
    VN, VC = vertices(base + [NEW]), vertices(base + [CMP])
    check('adding only 125a+25b >= 1: q in [1/60, 91/2000] with the same unique top vertex; '
          'adding only a+b <= 1/25: q in [2/75, 167/3600] with unique bottom vertex (0, 1/25, 2/75)',
          VN[0][2] == Fr(1, 60) and VN[-1][2] == Fr(91, 2000) and [v for v in VN if v[2] == VN[-1][2]] == [(Fr(1, 125), 0, Fr(91, 2000))]
          and VC[0][2] == Fr(2, 75) and VC[-1][2] == Fr(167, 3600) and [v for v in VC if v[2] == VC[0][2]] == [(0, Fr(1, 25), Fr(2, 75))])
    # dual cone of every pattern table -> all pattern inequalities, averaged
    idx = {l: k for k, l in enumerate(LABELS3)}
    def nullvec(rows):
        M = [list(map(Fr, r)) for r in rows]; piv = []; r = 0
        for c in range(5):
            k = next((i for i in range(r, 4) if M[i][c] != 0), None)
            if k is None: continue
            M[r], M[k] = M[k], M[r]; M[r] = [x / M[r][c] for x in M[r]]
            for i in range(4):
                if i != r and M[i][c] != 0: M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
            piv.append(c); r += 1
        if r != 4: return None
        f = [c for c in range(5) if c not in piv][0]; v = [Fr(0)] * 5; v[f] = Fr(1)
        for i, c in enumerate(piv): v[c] = -M[i][f]
        return v
    allc = []; nrays = []
    for S in EVEN_S:
        pv = [tuple(Pt[idx[CLASS_REP[c]]] for c in CLS) for Pt in PATTERNS[S]]
        rays = set()
        for sub in itertools.combinations(pv, 4):
            v = nullvec(sub)
            if v is None: continue
            for sg in (1, -1):
                L = [sg * x for x in v]
                if all(sum(l * p for l, p in zip(L, Pt)) >= 0 for Pt in pv):
                    mx = max(abs(x) for x in L); rays.add(tuple(x / mx for x in L))
        nrays.append(len(rays))
        for L in rays:
            phys = physical(L, S)
            allc.append(sum((SYM[nm[0]] * cf for nm, cf in phys.items()), Lin(0)))
    distinct = []
    for c in allc:
        if c != Lin(0) and not any(pos_multiple(c, e) for e in distinct): distinct.append(c)
    check('pattern cones: 9 extreme dual rays for each S (36 inequalities), 8 distinct after averaging, '
          'including 125a+25b>=1, a+b<=1/25 and the book constraint 57-300a-400b-1200q>=0',
          nrays == [9, 9, 9, 9] and len(distinct) == 8 and any(pos_multiple(c, NEW) for c in distinct)
          and any(pos_multiple(c, CMP) for c in distinct) and any(pos_multiple(c, B4) for c in distinct))
    V2 = vertices(base + distinct)
    top = (Fr(1, 125), Fr(0), Fr(91, 2000))
    check('with all pattern inequalities the range is still [2/75, 91/2000]; the top vertex satisfies every one of them '
          '(class masses 187/12000, 273/4000, 23/100, 91/2000, 201/500, 179/750)',
          V2[0][2] == Fr(2, 75) and V2[-1][2] == Fr(91, 2000) and all(c(*top) >= 0 for c in distinct)
          and [p(*top) for p in P] == [Fr(187, 12000), Fr(273, 4000), Fr(23, 100), Fr(91, 2000), Fr(201, 500), Fr(179, 750)])
    cc = Fr(3, 25) - 3 * a - b                                # c from 3a + b + c = 3/25
    B5, B6 = Lin(3, -30, -25, -60), Fr(9, 200) - b / 8 - cc * Fr(11, 36) - p1
    check('the top vertex also satisfies the two further book constraints: p3/288 + p5/864 - 2p6/384 >= 0, i.e. '
          '3-30a-25b-60q >= 0 (slack 3/100), and p1 <= 9/200 - b/8 - 11c/36 (slack 1/12000)',
          pos_multiple(p3 / 288 + p5 / 864 - 2 * p6 / 384, B5) and B5(*top) == Fr(3, 100) and B6(*top) == Fr(1, 12000))

# =============================================================================== (W) two finite graphs
def poly_coeffs(n, edges):
    """orbit weights as multilinear polynomials in the unknowns: {orbit: {mask: int coefficient >= 0}}"""
    out = {}
    for ob in ORBITS:
        coef = {}
        for conf in itertools.product(RAYS, repeat=n - 3):
            ray = list(REPS[ob]) + list(conf); c = 1; mask = 0
            for (i, j, w) in edges:
                r = rel(ray[i], ray[j])
                if w[0] == 'x':                       # ('x', k, y, z, s): weights (s*x_k, y, z)
                    if r == 0: mask |= 1 << w[1]; c *= w[4]
                    else: c *= w[2] if r == 1 else w[3]
                else:                                 # ('f', X, Y, Z)
                    c *= w[1 + r]
                if c == 0: break
            if c: coef[mask] = coef.get(mask, 0) + c
        out[ob] = coef
    return out
def ev(coef, x, skip=None):
    tot = 0
    for mask, c in coef.items():
        if skip is not None:
            if not mask >> skip & 1: continue
            mask &= ~(1 << skip)
        term = c; k = 0
        while mask:
            if mask & 1: term = term * x[k]
            mask >>= 1; k += 1
        tot += term
    return tot
C0, C2 = Fr(23, 200), Fr(9, 40)
def equations(Pc):
    def add(dst, src, m):
        for k, v in src.items(): dst[k] = dst.get(k, 0) + m * v
    Z = {}; N = [dict() for _ in range(6)]
    for ob in ORBITS:
        add(Z, Pc[ob], SIZE[ob])
        for k in range(3):
            if ob[k] == 0: add(N[k], Pc[ob], SIZE[ob])
            if ob[k] == 2: add(N[3 + k], Pc[ob], SIZE[ob])
    return N, Z
def fval(N, Z, x):
    z = ev(Z, x); return [ev(N[k], x) - (C0 if k < 3 else C2) * z for k in range(6)]
def float_inverse(M):
    n = len(M); A = [[float(M[i][j]) for j in range(n)] + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: abs(A[i][c])); A[c], A[p] = A[p], A[c]
        pv = A[c][c]; A[c] = [v / pv for v in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0.0:
                f = A[i][c]; A[i] = [u - f * v for u, v in zip(A[i], A[c])]
    return [[Fr(A[i][n + j]) for j in range(n)] for i in range(n)]
def krawczyk(N, Z, xc, r):
    lo = [v - r for v in xc]; hi = [v + r for v in xc]
    fx = fval(N, Z, xc)
    Jc = [[ev(N[k], xc, j) - (C0 if k < 3 else C2) * ev(Z, xc, j) for j in range(6)] for k in range(6)]
    Y = float_inverse(Jc)
    dZlo = [ev(Z, lo, j) for j in range(6)]; dZhi = [ev(Z, hi, j) for j in range(6)]
    Jlo = [[ev(N[k], lo, j) - (C0 if k < 3 else C2) * dZhi[j] for j in range(6)] for k in range(6)]
    Jhi = [[ev(N[k], hi, j) - (C0 if k < 3 else C2) * dZlo[j] for j in range(6)] for k in range(6)]
    ok = True; Kbox = []; ratio = 0.0
    for i in range(6):
        yf = sum(Y[i][j] * fx[j] for j in range(6)); rad = Fr(0)
        for k in range(6):
            mlo = mhi = Fr(0)
            for j in range(6):
                u, v = Y[i][j] * Jlo[j][k], Y[i][j] * Jhi[j][k]; mlo += min(u, v); mhi += max(u, v)
            dlt = 1 if i == k else 0
            rad += max(abs(dlt - mhi), abs(dlt - mlo))
        half = abs(yf) + r * rad
        ok &= half < r; ratio = max(ratio, float(half / r))
        Kbox.append((xc[i] - yf - r * rad, xc[i] - yf + r * rad))
    return ok, Kbox, ratio

HARD = ('f', 2, 1, 0)
def graph6():
    # A,B,C = 0,1,2; h1,h2,h3 = 3,4,5.  unknowns x1..x6 (index 0..5); h2h3 = (x2, 1, 521/5000) scaled by 5000
    e = [(0, 3, HARD), (1, 4, HARD), (2, 5, HARD),
         (3, 4, ('x', 0, 1, 1, 1)), (4, 5, ('x', 1, 5000, 521, 5000)), (3, 5, ('x', 2, 1, 1, 1)),
         (0, 4, ('x', 3, 1, 1, 1)), (1, 5, ('x', 4, 1, 1, 1)), (2, 3, ('x', 5, 1, 1, 1))]
    cen = ['7.680753384892', '7.474908885682', '6.790627484608', '1.323873461844', '1.221093611590', '1.254066309160']
    cone_ok = lambda lo: all(v >= 1 for v in lo) and lo[1] + Fr(521, 5000) >= 2
    return 6, e, cen, cone_ok, (Fr('0.0387704091'), Fr('0.0387704093'))
def graph7():
    # A,B,C = 0,1,2; h1..h4 = 3..6.  unknowns x1 h1h2, x2 h2h3, x3 h1h3 (z = 0), x4 C h1, x5 h1h4, x6 h3h4
    S8 = 10 ** 8
    e = [(0, 3, HARD), (1, 4, HARD), (2, 5, HARD),
         (3, 5, ('x', 2, 1, 0, 1)), (3, 4, ('x', 0, 1, 1, 1)), (4, 5, ('x', 1, 1, 1, 1)),
         (3, 6, ('x', 4, 1, 1, 1)), (5, 6, ('x', 5, 1, 1, 1)), (2, 3, ('x', 3, 1, 1, 1)),
         (0, 4, ('f', 119493254, S8, S8)), (4, 6, ('f', 190080605, S8, S8)), (1, 6, ('f', 148019918, S8, S8))]
    cen = ['6.164418854135', '5.476065453553', '4.432389328115', '1.249181315647', '3.811658399519', '5.347094640894']
    cone_ok = lambda lo: all(v >= 1 for v in lo) and lo[2] >= 2
    return 7, e, cen, cone_ok, (Fr('0.0388555174'), Fr('0.0388555177'))

def direct_check(n, edges, cen, Pc, orbits):
    """polynomial coefficients vs direct summation at the (integer-scaled) box centre, exact"""
    D = 10 ** 12; X = [int(Fr(c) * D) for c in cen]
    def w_int(w, r):
        if w[0] == 'x':
            return [w[4] * X[w[1]], D * w[2], D * w[3]][r]
        return w[1 + r]
    ok = True
    for ob in orbits:
        tot = 0
        for conf in itertools.product(RAYS, repeat=n - 3):
            ray = list(REPS[ob]) + list(conf); w = 1
            for (i, j, e) in edges:
                w *= w_int(e, rel(ray[i], ray[j]))
                if w == 0: break
            tot += w
        ok &= Fr(tot, D ** 6) == ev(Pc[ob], [Fr(c) for c in cen])
    return ok

def part_graphs():
    for name, G in [('6-vertex', graph6), ('7-vertex', graph7)]:
        n, edges, cen, cone_ok, (qa, qb) = G()
        Pc = poly_coeffs(n, edges); N, Z = equations(Pc)
        xc = [Fr(c) for c in cen]; r = Fr(1, 10 ** 9)
        orbs = ORBITS
        check('%s graph: orbit-weight polynomials agree exactly with direct summation at the box centre (%d orbits)'
              % (name, len(orbs)), direct_check(n, edges, cen, Pc, orbs))
        ok, K, ratio = krawczyk(N, Z, xc, r)
        check('%s graph: Krawczyk test on centre +- 1e-9 passes (max contraction %.1e), so exactly one '
              'solution of the six table equations lies in the box' % (name, ratio), ok)
        check('%s graph: every edge is in the radial cone on the whole box' % name, cone_ok([v - r for v in xc]))
        lo = [v - r for v in xc]; hi = [v + r for v in xc]
        q_lo = 72 * ev(Pc[(2, 2, 2)], lo) / ev(Z, hi); q_hi = 72 * ev(Pc[(2, 2, 2)], hi) / ev(Z, lo)
        klo = [k[0] for k in K]; khi = [k[1] for k in K]
        k_lo = 72 * ev(Pc[(2, 2, 2)], klo) / ev(Z, khi); k_hi = 72 * ev(Pc[(2, 2, 2)], khi) / ev(Z, klo)
        check('%s graph: on the whole box %.13f <= q <= %.13f (on K(X): width %.1e), inside the stated (%s, %s), '
              'above 457/12000' % (name, float(q_lo), float(q_hi), float(k_hi - k_lo), float(qa), float(qb)),
              qa < q_lo <= k_lo <= k_hi <= q_hi < qb and q_lo > Fr(457, 12000))

if __name__ == '__main__':
    part('model', part_model)
    part('pattern table', part_patterns)
    part('read-out of the functionals', part_readout)
    part('lemma on random graphs', part_lemma)
    part('(*) on random graphs', part_star)
    part('T-expansion and the general form', part_general)
    part('the two stars', part_stars)
    part('algebra and vertex enumeration', part_algebra)
    part('finite graphs', part_graphs)
    print('RESULT: as stated' if not FAILS else 'RESULT: FAILED')
    sys.exit(0 if not FAILS else 1)
