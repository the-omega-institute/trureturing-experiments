#!/usr/bin/env python3
"""Replay for the note "Chart transitions, gated phases and their holonomy group".

Standard library only.  Every check prints one line starting with [ok] or
[FAIL]; an error inside one section is reported as one failed check and the
other sections still run.  When all checks pass the last line is
"RESULT: as stated" and the exit status is 0, otherwise the last line is
"RESULT: FAILED" and the exit status is 1.

Encoding.  An address is w in {0,...,63} with the base-4 digits
m_k = floor(w / 4^k) mod 4, k = 0, 1, 2 (Section 38.53.1).  A digit
d = b0 + 2 b1 is read as the element b0 + b1*omega of F_4 = {0, 1, omega,
omega^2}, omega^2 = omega + 1, so that the XOR of two addresses is their sum in
F_4^3.  A permutation of n points is a tuple p with p[x] the image of x, and
(p o q)(x) = p[q[x]].  Group elements are also handled by their index in the
sorted list of the 192 permutations of the group G.
"""

import random
import sys
import time

T0 = time.time()
FAILED = []
COUNT = [0]


def check(ok, text):
    COUNT[0] += 1
    print(('[ok] ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILED.append(text)


N = 64
ID = tuple(range(N))


def comp(p, q):
    return tuple(p[x] for x in q)


def inverse(p):
    r = [0] * len(p)
    for x, y in enumerate(p):
        r[y] = x
    return tuple(r)


def power(p, k):
    r = tuple(range(len(p)))
    for _ in range(k):
        r = comp(p, r)
    return r


def closure(gens):
    """All products of the generators (a finite group of permutations)."""
    gens = list(dict.fromkeys(gens))
    start = tuple(range(len(gens[0])))
    seen = {start}
    frontier = [start]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = comp(g, x)
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return seen


def translation(v):
    return tuple(x ^ v for x in range(N))


# ---------------------------------------------------------------------------
# 1. The maps as printed: equations (38.53.3) and (39.20.8)
# ---------------------------------------------------------------------------

MU = (0, 2, 3, 1)          # mu : 0 -> 0, 1 -> 2, 2 -> 3, 3 -> 1   (38.53.3)


def r2(m):
    return MU[m ^ 2] ^ 2   # r_2(m) = mu(m xor 2) xor 2


def R42_of(u):
    return sum(r2((u >> (2 * k)) & 3) << (2 * k) for k in range(3))


R42 = tuple(R42_of(u) for u in range(N))
T = [translation(a ^ 42) for a in range(N)]                 # T_a(w) = w xor (a xor 42)
R = [comp(T[a], comp(R42, T[a])) for a in range(N)]        # R_{omega,a} = T_a o R42 o T_a


def section_maps():
    check(tuple(r2(m) for m in range(4)) == (1, 3, 2, 0),
          'r_2 = mu(m xor 2) xor 2 sends 0 -> 1 -> 3 -> 0 and fixes 2 (Sections 38.53.1, 38.57)')
    orbits = set()
    for u in range(N):
        orbits.add(frozenset((u, R42[u], R42[R42[u]])))
    check([u for u in range(N) if R42[u] == u] == [42] and power(R42, 3) == ID
          and sorted(len(o) for o in orbits) == [1] + [3] * 21,
          'R42 has the single fixed address 42, R42^3 = id, and 21 orbits of three addresses')
    Ri = inverse(R42)
    check((R42[0], R42[21], R42[63]) == (21, 63, 0)
          and (Ri[2], Ri[10], Ri[21], Ri[42], Ri[0]) == (62, 58, 0, 42, 63),
          'R42(0, 21, 63) = (21, 63, 0) and R42^-1(2, 10, 21, 42, 0) = (62, 58, 0, 42, 63) as printed')
    check(all(comp(T[a], T[a]) == ID and T[a][a] == 42 for a in range(N)),
          'T_a^2 = id and T_a(a) = 42 for all 64 centres a')
    check(all([w for w in range(N) if R[a][w] == w] == [a] for a in range(N)),
          'Fix(R_{omega,a}) = {a} for all 64 centres a')
    check(all(w ^ R[a][w] ^ R[a][R[a][w]] == a for a in range(N) for w in range(N)),
          'w xor R_{omega,a}(w) xor R_{omega,a}^2(w) = a on all 4096 pairs (a, w)')
    check(all(comp(T[b], inverse(T[a])) == translation(a ^ b) for a in range(N) for b in range(N)),
          'T_b o T_a^-1 is the translation by a xor b for all 4096 pairs (a, b)')


# ---------------------------------------------------------------------------
# 2. The gated phase is a homothety (Proposition 1)
# ---------------------------------------------------------------------------

def lin2(M, x):
    return (M[0] if x & 1 else 0) ^ (M[1] if x & 2 else 0)


def f4mul(x, y):
    a0, a1, b0, b1 = x & 1, x >> 1, y & 1, y >> 1
    c0 = (a0 & b0) ^ (a1 & b1)
    c1 = (a0 & b1) ^ (a1 & b0) ^ (a1 & b1)
    return c0 | (c1 << 1)


def scal(c, w):
    """multiply the vector w of F_4^3 by the scalar c of F_4"""
    return sum(f4mul(c, (w >> (2 * k)) & 3) << (2 * k) for k in range(3))


OMEGA = 2
A = tuple(scal(OMEGA, w) for w in range(N))      # multiplication by omega on F_4^3
A2 = comp(A, A)
AP = [ID, A, A2]


def section_homothety():
    GL2 = [(c0, c1) for c0 in range(1, 4) for c1 in range(1, 4) if c0 != c1]
    sols = [(M, c) for M in GL2 for c in range(4)
            if all(r2(x) == lin2(M, x) ^ c for x in range(4))]
    check(sols == [((2, 3), 1)],
          'on one digit r_2(x) = M x xor 1 for exactly one F_2-linear M and c: M(1) = 2, M(2) = 3, c = 1')
    M = (2, 3)
    check(all(lin2(M, lin2(M, lin2(M, x))) == x for x in range(4)) and lin2(M, 1) != 1
          and all(lin2(M, lin2(M, x)) ^ lin2(M, x) ^ x == 0 for x in range(4)),
          'M has order 3 and M^2 + M + I = 0 over F_2')
    check(all(lin2(M, x) == f4mul(OMEGA, x) for x in range(4))
          and f4mul(OMEGA, OMEGA) == 3 and f4mul(3, OMEGA) == 1,
          'M is multiplication by omega in F_4 (omega = 2, omega^2 = 3 = omega + 1)')
    check(all(R42[w] == A[w] ^ 21 for w in range(N)) and all(A2[w] == A[w] ^ w for w in range(N)),
          'R42(w) = A w xor 21 with A = M + M + M, and A^2 = A + I')
    check(all(R[a][w] == A[w] ^ A2[a ^ 42] ^ 21 for a in range(N) for w in range(N))
          and sorted(A2[a ^ 42] ^ 21 for a in range(N)) == list(range(N)),
          'R_{omega,a}(w) = A w xor (A^2 (a xor 42) xor 21); the 64 translation parts are all of F_2^6')
    check(all(R[a][w] == a ^ scal(OMEGA, w ^ a) for a in range(N) for w in range(N)),
          'R_{omega,a}(w) = a + omega (w - a): the homothety of F_4^3 with centre a and ratio omega')


# ---------------------------------------------------------------------------
# 3. The group (Theorem 1)
# ---------------------------------------------------------------------------

G_SET = closure(T + R)
ELEMS = sorted(G_SET)
IDX = {e: i for i, e in enumerate(ELEMS)}
n = len(ELEMS)
MUL = [[IDX[comp(x, y)] for y in ELEMS] for x in ELEMS]
INV = [IDX[inverse(x)] for x in ELEMS]
E = IDX[ID]


def phi_of(e):
    L = tuple(e[x] ^ e[0] for x in range(N))
    return AP.index(L) if L in AP else None


PHI = [phi_of(e) for e in ELEMS]
iT = [IDX[t] for t in T]
iR = [IDX[r] for r in R]
iV = sorted(IDX[translation(v)] for v in range(N))
CB = []
for x in range(n):
    m = 0
    for y in range(n):
        if MUL[x][y] == MUL[y][x]:
            m |= 1 << y
    CB.append(m)
CONJ = [[MUL[MUL[g][x]][INV[g]] for x in range(n)] for g in range(n)]
FIXM = [sum(1 << w for w in range(N) if e[w] == w) for e in ELEMS]


def gen_closure(gens):
    seen = {E}
    frontier = [E]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = MUL[g][x]
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return seen


def f4span(vecs):
    S = {0}
    frontier = [0]
    while frontier:
        new = []
        for x in frontier:
            for y in [x ^ v for v in vecs] + [A[x]]:
                if y not in S:
                    S.add(y)
                    new.append(y)
        frontier = new
    return S


def section_group():
    affine = {tuple(AP[k][x] ^ b for x in range(N)) for k in range(3) for b in range(N)}
    check(n == 192 and G_SET == affine,
          '<T_a, R_{omega,a}> has order 192 and is {w -> omega^k w + b : k in Z/3, b in F_4^3}')
    check(closure(R) == G_SET and closure(T) == {translation(v) for v in range(N)},
          'the 64 gated phases alone generate the same group; the 64 charts generate the 64 translations')
    check(None not in PHI and all(PHI[MUL[x][y]] == (PHI[x] + PHI[y]) % 3 for x in range(n) for y in range(n))
          and all(PHI[i] == 0 for i in iT) and all(PHI[i] == 1 for i in iR),
          'phi (exponent of the linear part) is a homomorphism G -> Z/3 with phi(T_a) = 0, phi(R_{omega,a}) = 1')
    check(any(MUL[x][y] != MUL[y][x] for x in range(n) for y in range(n)), 'G is not abelian')
    comms = {MUL[MUL[x][y]][MUL[INV[x]][INV[y]]] for x in range(n) for y in range(n)}
    check(sorted(comms) == iV and gen_closure(list(comms)) == set(iV) and n // len(iV) == 3,
          'the commutators are exactly the 64 translations; [G,G] = F_2^6 and G/[G,G] = C_3')
    classes = []
    seen = set()
    for x in range(n):
        if x not in seen:
            cl = frozenset(CONJ[g][x] for g in range(n))
            seen |= cl
            classes.append(cl)
    sizes = sorted(len(c) for c in classes)
    check(len(classes) == 24 and sizes == [1] + [3] * 21 + [64, 64],
          'G has 24 conjugacy classes: {id}, 21 classes of 3 translations, 2 classes of 64 homotheties')
    rays = {frozenset((42 ^ ELEMS[x][0]) for x in c) for c in classes if len(c) == 3}
    r42orbits = {frozenset((u, R42[u], R42[R42[u]])) for u in range(N) if u != 42}
    check(rays == r42orbits and all(all(PHI[x] == 0 for x in c) for c in classes if len(c) == 3),
          'the 21 classes of translations {t_v, t_{omega v}, t_{omega^2 v}} are the 21 three-phase rays 42 + F_4^* v')
    cent = {}
    for x in range(n):
        cent.setdefault('id' if x == E else ('translation' if PHI[x] == 0 else 'homothety'),
                        set()).add(bin(CB[x]).count('1'))
    check(cent == {'id': {192}, 'translation': {64}, 'homothety': {3}},
          'centralizer orders: 64 for a translation other than id, 3 for a homothety')
    fixers = {}
    frob = True
    for x in range(n):
        fx = [w for w in range(N) if ELEMS[x][w] == w]
        if x != E and len(fx) > 1:
            frob = False
        if len(fx) == 1:
            fixers.setdefault(fx[0], set()).add(x)
    check(frob and all(fixers.get(a) == {iR[a], INV[iR[a]]} for a in range(N)),
          'no element other than id fixes two addresses; the stabilizer of a is <R_{omega,a}> (order 3)')
    sylow = {frozenset((E, iR[a], INV[iR[a]])) for a in range(N)}
    selfnorm = all({g for g in range(n) if frozenset(CONJ[g][x] for x in s) == s} == set(s) for s in sylow)
    check(len(sylow) == 64 and all(len(s) == 3 for s in sylow) and selfnorm,
          'the 64 subgroups <R_{omega,a}> are distinct and each is its own normalizer')
    # subfamilies of gated phases
    ok = True
    for S in [(a, b) for a in range(N) for b in range(a + 1, N)] + \
             [(a, b, c) for a in range(N) for b in range(a + 1, N) for c in range(b + 1, N)]:
        W = f4span([s ^ S[0] for s in S])
        H = gen_closure([iR[s] for s in S])
        ok = ok and len(H) == 3 * len(W) and {ELEMS[h][0] for h in H if PHI[h] == 0} == W
    check(ok, 'for all 43680 sets of 2 or 3 centres S: <R_{omega,a} : a in S> has order 3 |W| and '
              'translation part W = F_4-span of S - S; at most 48 < 192')
    rng = random.Random(3920)
    ok = True
    for _ in range(3000):
        S = rng.sample(range(N), 4)
        W = f4span([s ^ S[0] for s in S])
        ok = ok and len(gen_closure([iR[s] for s in S])) == 3 * len(W)
    check(ok, 'the same order formula on 3000 random sets of four centres')
    ex1 = len(gen_closure([iR[s] for s in (42, 43, 46, 58)]))
    ex2 = len(gen_closure([iR[s] for s in (42, 43, 40, 46)]))
    check(ex1 == 192 and ex2 == 48,
          'centres 42, 43, 46, 58 generate G; centres 42, 43, 40, 46 (F_2-independent differences 1, 2, 4, '
          'but 2 = omega * 1) only a subgroup of order 48')
    return classes


# ---------------------------------------------------------------------------
# 4. Actions on 4096 points (Remark 1)
# ---------------------------------------------------------------------------

def section_4096():
    def lift_cell(p):          # h = p3 + 8 n3 + 64 u6, act on u6 only
        return tuple((h & 63) | (p[h >> 6] << 6) for h in range(4096))

    def lift_pair(p):          # the same map on both halves of (x, y)
        return tuple(p[h & 63] | (p[h >> 6] << 6) for h in range(4096))

    small = [R[42], R[43], R[46], R[58]]
    for name, lift in (('the u6 field of the 12-bit cell (38.53.1)', lift_cell),
                       ('both halves of a pair of addresses', lift_pair)):
        H = closure([lift(p) for p in small])
        inj = len({lift(e) for e in ELEMS}) == 192
        check(len(H) == 192 and inj and all(lift(p) in H for p in T + R),
              f'acting on {name}: the 128 maps generate a faithful copy of G, order 192')
    FT = tuple(T[h >> 6][h & 63] | ((h >> 6) << 6) for h in range(4096))
    FR = tuple(R[h >> 6][h & 63] | ((h >> 6) << 6) for h in range(4096))
    check(len(closure([FT, FR])) == 12,
          'the two fibred maps (a, w) -> (a, T_a w) and (a, w) -> (a, R_{omega,a} w) generate a group of order 12')


# ---------------------------------------------------------------------------
# 5. Holonomy on a lattice (Theorems 2 and 3)
# ---------------------------------------------------------------------------

RP = [[E, iR[a], INV[iR[a]]] for a in range(N)]      # R_{omega,a}^k, k = 0, 1, 2
TR = [[IDX[translation(a ^ b)] for b in range(N)] for a in range(N)]


def section_holonomy():
    rng = random.Random(3921)
    # (i) charts on all edges of a spacetime plaquette, with and without the chart switch
    ok_switch = ok_plain = True
    nonflat = 0
    for _ in range(4000):
        ai0, aj0, ai1, aj1 = (rng.randrange(N) for _ in range(4))
        e1, e2, e3, e4 = TR[ai0][aj0], TR[aj0][aj1], TR[aj1][ai1], TR[ai1][ai0]
        ok_switch = ok_switch and MUL[e4][MUL[e3][MUL[e2][e1]]] == E
        hol = MUL[e3][e1]
        ok_plain = ok_plain and hol == IDX[translation(ai0 ^ aj0 ^ ai1 ^ aj1)]
        nonflat += hol != E
    check(ok_switch, 'chart transitions on every edge, the switch T_{a(t+1)} T_{a(t)}^-1 on time edges: '
                     'plaquette holonomy = id (4000 random plaquettes)')
    check(ok_plain and nonflat > 0,
          'identity on time edges instead: holonomy = translation by a_i(t)+a_j(t)+a_i(t+1)+a_j(t+1), '
          f'non-trivial in {nonflat} of 4000 random plaquettes')
    # (ii) the literal composition, all a_i, a_j, k
    ok = all(MUL[TR[ai][aj]][RP[ai][k]] == MUL[RP[aj][k]][TR[ai][aj]]
             == MUL[MUL[iT[aj]][RP[42][k]]][iT[ai]]
             for ai in range(N) for aj in range(N) for k in range(3))
    check(ok, 'T_{a_j} T_{a_i}^-1 R_{omega,a_i}^k = R_{omega,a_j}^k T_{a_j} T_{a_i}^-1 '
              '= T_{a_j} R42^k T_{a_i} for all 12288 (a_i, a_j, k)')
    ok = True
    for _ in range(3000):
        sites = rng.randint(1, 9)
        a = [rng.randrange(N) for _ in range(sites)]
        path = [0] + [rng.randrange(sites) for _ in range(rng.randint(0, 11))] + [0]
        hol, net = E, 0
        for s, t in zip(path, path[1:]):
            k = rng.randrange(-4, 5)
            net += k
            hol = MUL[MUL[TR[a[s]][a[t]]][RP[a[s]][k % 3]]][hol]
        ok = ok and hol == RP[a[0]][net % 3]
    check(ok, 'with these edges every closed path from site i_0 has holonomy R_{omega,a(i_0)}^(net gate count) '
              '(3000 random closed paths)')
    # (iii) gated phases kept in fixed addresses
    ok = all(MUL[INV[iR[b]]][iR[a]] == IDX[translation(A[a ^ b])]
             and MUL[iR[a]][INV[iR[b]]] == IDX[translation(A2[a ^ b])]
             for a in range(N) for b in range(N))
    check(ok, 'R_b^-1 o R_a = translation by omega (a + b) and R_a o R_b^-1 = translation by omega^2 (a + b), '
              'all 4096 pairs')
    # (iv) gauge covariance of the holonomy of a random connection on a random graph
    ok = True
    for _ in range(500):
        sites = rng.randint(1, 7)
        path = [0] + [rng.randrange(sites) for _ in range(rng.randint(0, 9))] + [0]
        U = {}
        for s, t in zip(path, path[1:]):
            if (s, t) not in U:
                U[(s, t)] = rng.randrange(n)
                U[(t, s)] = INV[U[(s, t)]]
        g = [rng.randrange(n) for _ in range(sites)]
        h1 = h2 = E
        cnt = 0
        for s, t in zip(path, path[1:]):
            h1 = MUL[U[(s, t)]][h1]
            h2 = MUL[MUL[MUL[g[t]][U[(s, t)]]][INV[g[s]]]][h2]
            cnt += PHI[U[(s, t)]]
        ok = ok and h2 == CONJ[g[0]][h1] and PHI[h1] == cnt % 3
    check(ok, 'gauge transformation U_ij -> g_j U_ij g_i^-1 conjugates the holonomy by g(i_0); '
              'phi(holonomy) = sum of phi over the edges (500 random cases)')


# ---------------------------------------------------------------------------
# 6. Flat connections on the periodic lattice (Theorem 4)
# ---------------------------------------------------------------------------

def bits(m):
    while m:
        low = m & -m
        yield low.bit_length() - 1
        m ^= low


def hom_count(k, mask):
    """number of pairwise commuting k-tuples with entries in mask"""
    if k == 0:
        return 1
    if k == 1:
        return bin(mask).count('1')
    return sum(hom_count(k - 1, mask & CB[x]) for x in bits(mask))


def tuples(k):
    out = []

    def rec(prefix, mask):
        if len(prefix) == k:
            out.append(tuple(prefix))
            return
        for x in bits(mask):
            rec(prefix + [x], mask & CB[x])
    rec([], (1 << n) - 1)
    return out


def code(t):
    c = 0
    for x in t:
        c = c * n + x
    return c


def section_flat():
    full = (1 << n) - 1
    H = [hom_count(k, full) for k in range(1, 5)]
    check(H == [64 ** k + 64 * (3 ** k - 1) for k in range(1, 5)] == [192, 4608, 263808, 16782336],
          f'|Hom(Z^k, G)| = 64^k + 64 (3^k - 1) for k = 1..4: {H}')
    expected = {1: 24, 2: 1374, 3: 87408}
    for k in (1, 2, 3):
        t1 = time.time()
        tup = tuples(k)
        seen = bytearray(n ** k)
        reps = []
        for t in tup:
            if seen[code(t)]:
                continue
            if k == 3:
                x, y, z = t
                orb = {(C[x] * n + C[y]) * n + C[z] for C in CONJ}
            else:
                orb = {code([C[x] for x in t]) for C in CONJ}
            for c in orb:
                seen[c] = 1
            reps.append((t, len(orb)))
        by = {}
        for t, size in reps:
            by.setdefault(tuple(PHI[x] for x in t), []).append(size)
        zero = by.pop((0,) * k)
        ok = (len(tup) == H[k - 1] and sum(s for _, s in reps) == len(tup)
              and sorted(zero) == [1] + [3] * ((64 ** k - 1) // 3)
              and len(by) == 3 ** k - 1 and all(v == [64] for v in by.values()))
        check(len(reps) == expected[k] and ok,
              f'Hom(Z^{k}, G)/G by enumerating the {len(tup)} commuting {k}-tuples and marking orbits: '
              f'{len(reps)} = {len(zero)} with phi = 0 (one of size 1, the others of size 3) + {len(by)} with '
              f'phi != 0 (one class of size 64 for each value) [{time.time() - t1:.1f} s]')
        common = 0
        for t, _ in reps:
            m = (1 << N) - 1
            for x in t:
                m &= FIXM[x]
            common += m != 0
        check(common == 3 ** k,
              f'{common} = 3^{k} of these classes have holonomies with a common fixed address, '
              f'i.e. are gauge equivalent to a connection with values in one <R_{{omega,a}}>')
        burn = sum(hom_count(k, CB[g]) for g in range(n))
        check(burn % n == 0 and burn // n == expected[k] == (64 ** k - 1) // 3 + 3 ** k,
              f'Burnside: sum over g of |Hom(Z^{k}, C_G(g))| = {burn} = {n} * {burn // n}; '
              f'closed form (64^{k} - 1)/3 + 3^{k} = {(64 ** k - 1) // 3 + 3 ** k}')
        # translation-only gauge: Burnside over the 64 translations
        burnV = sum(hom_count(k, CB[g]) for g in iV)
        check(burnV % 64 == 0 and burnV // 64 == 64 ** k + 3 ** k - 1,
              f'with only translations as gauge transformations: {burnV // 64} = 64^{k} + 3^{k} - 1 classes')
    # representatives of the classes with phi != 0
    ok = True
    for ks in [(k1, k2, k3) for k1 in range(3) for k2 in range(3) for k3 in range(3)]:
        if ks == (0, 0, 0):
            continue
        rep = tuple(RP[42][k] for k in ks)
        orb = {tuple(CONJ[g][x] for x in rep) for g in range(n)}
        ok = ok and orb == {tuple(RP[a][k] for k in ks) for a in range(N)}
    check(ok, 'for each non-zero (k1,k2,k3) in (Z/3)^3 the class is {(R_a^k1, R_a^k2, R_a^k3) : a = 0..63}')
    rng = random.Random(3922)
    ok = True
    for _ in range(2000):
        u, v, w = (rng.randrange(N) for _ in range(3))
        rep = tuple(IDX[translation(x)] for x in (u, v, w))
        orb = {tuple(CONJ[g][x] for x in rep) for g in range(n)}
        ok = ok and orb == {tuple(IDX[translation(AP[j][x])] for x in (u, v, w)) for j in range(3)}
    check(ok, 'the class of three translations (u, v, w) is {(omega^j u, omega^j v, omega^j w)} '
              '(2000 random triples)')


# ---------------------------------------------------------------------------
# 7. Class functions (Remark 2)
# ---------------------------------------------------------------------------

def dot(u, v):
    return bin(u & v).count('1') & 1


def section_characters(classes):
    chars = {}
    for u in range(1, N):
        chi = tuple(sum(1 - 2 * dot(u, AP[j][v]) for j in range(3)) for v in range(N))
        chars.setdefault(chi, []).append(u)
    distinct = list(chars)
    norms = [sum(c * c for c in chi) for chi in distinct]
    inner = all(sum(x * y for x, y in zip(c1, c2)) == 0
                for i, c1 in enumerate(distinct) for c2 in distinct[i + 1:])
    kernels = [sum(1 for v in range(N) if chi[v] == 3) for chi in distinct]
    check(len(distinct) == 21 and all(nr == n for nr in norms) and inner
          and 3 * 1 + 21 * 9 == n and 3 + 21 == len(classes),
          'the 63 characters induced from the non-trivial characters of F_2^6 give 21 distinct irreducible '
          'characters of degree 3; with the 3 linear ones these are all 24')
    check(kernels == [16] * 21,
          'each irreducible character of degree 3 is trivial on 16 translations, the linear ones on all 64: '
          'G has no faithful irreducible representation')
    perm = {}
    for x in range(n):
        typ = 'id' if x == E else ('translation' if PHI[x] == 0 else 'homothety')
        perm.setdefault(typ, set()).add(sum(1 for w in range(N) if ELEMS[x][w] == w))
    check(perm == {'id': {64}, 'translation': {0}, 'homothety': {1}},
          'the permutation character of the 64 addresses takes the values 64, 0, 1 on id, '
          'translations, homotheties')


def main():
    state = {}
    steps = [
        ('maps', section_maps),
        ('homothety', section_homothety),
        ('group', lambda: state.update(classes=section_group())),
        ('4096 points', section_4096),
        ('holonomy', section_holonomy),
        ('flat connections', section_flat),
        ('class functions', lambda: section_characters(state['classes'])),
    ]
    for name, step in steps:
        try:
            step()
        except Exception as exc:  # a failed premise stops only its own section
            check(False, f'section "{name}" stopped: {type(exc).__name__}: {exc}')
    print(f'{COUNT[0]} checks in {time.time() - T0:.0f} s')
    if FAILED:
        print('RESULT: FAILED')
        sys.exit(1)
    print('RESULT: as stated')


if __name__ == '__main__':
    main()
