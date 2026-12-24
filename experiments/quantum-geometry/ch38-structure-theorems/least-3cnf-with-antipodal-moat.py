"""Finite checks for the note on the least 3-CNF with a unique solution and an antipodal moat.

Coordinates (Section 2 of the note). Fix the unique solution w*. An assignment v is identified
with its flip set Z = {i : v_i != w*_i}, stored as a bitmask. A clause on three distinct
variables is identified with the pair (P, N) of bitmasks: P holds the variables whose literal
is true at w*, N the others. The clause is falsified at Z iff P is a subset of Z and N is
disjoint from Z ("the clause covers Z"). Type 1, 2, 3 means |P| = 1, 2, 3: critical clauses,
moat clauses and seeds. Variables are numbered from 0.

What is checked:
  1. Lemmas 1 and 2, exhaustively for small n.
  2. Theorem 1: the construction F(n, d) for n = 4..9 and every d <= n(n-3)/2, by evaluating
     all 2^n assignments, and at the literal level for n <= 7.
  3. Theorem 2: Lemma 3 for n = 4..8, the chain of feasible formulas through every size for
     n = 4, 5, 6, and the largest admissible seed family for n = 4, 5.
  4. Lemma 4 (elimination) on random configurations, with a mutation that must be caught.
  5. Theorem 3, the proof of the base claim: the counts of Lemma 6, which exclude 92 rows, the 52
     counting certificates, the 15 certificates for the row A with Q = {5,6}, and the case split and
     8 certificates for the row C5 (the data are written out below and in the appendix of the
     note). The row C6 has a hand proof only.
  6. Theorem 3, cross-checks: an exact search written here finds no completion of any of the
     147 rows; it is validated by brute force; independently of Lemma 4 and of the case
     analysis, the same search shows U(n) >= n + 4 for n = 4..7.
  7. Section 3: the 32-clause formula of Section 38.29.1 and its 16-clause and 20-clause
     sub-formulas; Proposition 5 (constructions for d <= 9, all invariant formulas with at
     most 13 + 6d clauses for d <= 3).

Not checked: Theorems 1-3 and Lemma 4 for n beyond these ranges (they rest on the written
proofs), and the arguments of Lemmas 6, 7, 8 and of the row C6 themselves (Section 9.4 of the
note); the program checks the counts and the certificates that these arguments use.
"""
import itertools
import random
import sys
from math import comb

CHECKS = [0, 0]


def check(claim, got, expected):
    CHECKS[0] += 1
    if got == expected:
        print("ok   " + claim)
    else:
        CHECKS[1] += 1
        print("FAIL %s: got %r, expected %r" % (claim, got, expected))


def bits(s):
    m = 0
    for i in s:
        m |= 1 << i
    return m


def popc(x):
    return bin(x).count("1")


def candidates(n):
    """All clauses satisfied by w*: pairs (P, N), P nonempty, |P| + |N| = 3, disjoint."""
    out = []
    for S in itertools.combinations(range(n), 3):
        for mask in range(1, 8):
            P = bits(S[t] for t in range(3) if mask >> t & 1)
            out.append((P, bits(S) & ~P))
    return out


def covers(c, Z):
    P, N = c
    return Z & P == P and Z & N == 0


def covered_sets(F, n):
    """Bitmask over flip sets Z (bit Z set iff some clause of F covers Z)."""
    full = (1 << n) - 1
    cov = 0
    for P, N in F:
        free = full & ~(P | N)
        sub = free
        while True:
            cov |= 1 << (P | sub)
            if sub == 0:
                break
            sub = (sub - 1) & free
    return cov


def unique_solution(F, n):
    """(U1) and (U2): w* satisfies every clause and every nonempty Z is covered."""
    for P, N in F:
        if P == 0 or P & N or popc(P) + popc(N) != 3 or (P | N) >> n:
            return False
    if len(set(F)) != len(F):
        return False
    return covered_sets(F, n) == (1 << (1 << n)) - 2


def f_value(F, Z):
    return sum(1 for c in F if covers(c, Z))


def depth(F, n):
    """min over the n neighbours v of the antipode of f(v) - f(antipode)."""
    full = (1 << n) - 1
    f0 = f_value(F, full)
    return min(f_value(F, full ^ (1 << i)) for i in range(n)) - f0


def feasible(F, n, d):
    return unique_solution(F, n) and depth(F, n) >= d


def to_literals(F, n, wstar):
    """Back to literal clauses: a set of (variable, value making the literal true)."""
    out = []
    for P, N in F:
        cl = []
        for i in range(n):
            wi = wstar >> i & 1
            if P >> i & 1:
                cl.append((i, wi))
            elif N >> i & 1:
                cl.append((i, 1 - wi))
        out.append(frozenset(cl))
    return out


def falsified(clauses, v):
    return sum(1 for cl in clauses if all((v >> i & 1) != val for i, val in cl))


# --------------------------------------------------------------------------- Lemmas 1, 2
def section_lemmas():
    for n in (4, 5):
        lit_clauses = set()
        for S in itertools.combinations(range(n), 3):
            for vals in itertools.product((0, 1), repeat=3):
                lit_clauses.add(frozenset(zip(S, vals)))
        bad = 0
        for wstar in range(1 << n):
            images = set()
            for cl in lit_clauses:
                P = bits(i for i, val in cl if (wstar >> i & 1) == val)
                N = bits(i for i, val in cl if (wstar >> i & 1) != val)
                images.add((P, N))
                for v in range(1 << n):
                    fals = all((v >> i & 1) != val for i, val in cl)
                    if fals != covers((P, N), v ^ wstar):
                        bad += 1
                if (P != 0) != (not all((wstar >> i & 1) != val for i, val in cl)):
                    bad += 1
            if len(images) != len(lit_clauses) or len(images) != comb(n, 3) * 8:
                bad += 1
        check("Lemma 1, n=%d: clauses <-> pairs (P,N) is a bijection for every w*; v falsifies a "
              "clause iff its flip set is covered; w* satisfies it iff P is nonempty" % n, bad, 0)
    for n in range(4, 10):
        full = (1 << n) - 1
        bad = 0
        for c in candidates(n):
            P, N = c
            k = popc(P)
            for i in range(n):
                bad += covers(c, 1 << i) != (P == 1 << i)
                bad += covers(c, full ^ (1 << i)) != ((k == 3 and not P >> i & 1) or N == 1 << i)
            bad += covers(c, full) != (k == 3)
        check("Lemma 2, n=%d: a clause covers {i} iff P={i}, covers [n] iff it is a seed, covers "
              "[n]-{i} iff it is a seed avoiding i or N={i} (all %d clauses)" % (n, len(candidates(n))),
              bad, 0)
        cnt = [sum(1 for P, N in candidates(n) if N == 1 << i and popc(P) == 2) for i in range(n)]
        check("n=%d: exactly C(n-1,2) = %d moat clauses at each variable" % (n, comb(n - 1, 2)),
              cnt, [comb(n - 1, 2)] * n)


# --------------------------------------------------------------------------- Theorem 1
def construction(n, d):
    """F(n,d) with T = {0,1,2}."""
    T = [0, 1, 2]
    F = [(bits([t]), bits(x for x in T if x != t)) for t in T]
    F += [(bits([i]), bits([0, 1])) for i in range(3, n)]
    F.append((bits(T), 0))
    F += [(bits(x for x in T if x != t), bits([t])) for t in T]
    for i in range(n):
        pool = [bits(Q) for Q in itertools.combinations([x for x in range(n) if x != i], 2)]
        if i in T:
            pool = [Q for Q in pool if Q != bits(x for x in T if x != i)]
        F += [(Q, bits([i])) for Q in pool[:d]]
    return F


def profile(F, n):
    t = [sum(1 for P, N in F if popc(P) == k) for k in (1, 2, 3)]
    a = [sum(1 for P, N in F if popc(P) == 3 and P >> i & 1) for i in range(n)]
    b = [sum(1 for P, N in F if N == 1 << i and popc(P) == 2) for i in range(n)]
    crit = [sum(1 for P, N in F if P == 1 << i) for i in range(n)]
    return t, a, b, crit


def section_theorem1():
    pairs = 0
    for n in range(4, 10):
        dmax = n * (n - 3) // 2
        check("n=%d: C(n-1,2) - 1 = n(n-3)/2 = %d" % (n, dmax), comb(n - 1, 2) - 1, dmax)
        for d in range(dmax + 1):
            F = construction(n, d)
            t, a, b, crit = profile(F, n)
            got = (len(F), unique_solution(F, n), depth(F, n), t[2], crit,
                   [b[i] - a[i] for i in range(n)])
            exp = (n + 4 + d * n, True, d, 1, [1] * n, [d] * n)
            lit = ""
            if n <= 7:
                wstar = int("10" * n, 2) & ((1 << n) - 1)
                L = to_literals(F, n, wstar)
                anti = wstar ^ ((1 << n) - 1)
                sols = [v for v in range(1 << n) if falsified(L, v) == 0]
                gap = min(falsified(L, anti ^ (1 << i)) for i in range(n)) - falsified(L, anti)
                got += (len(set(L)), sols, gap)
                exp += (len(F), [wstar], d)
                lit = "; literal clauses with w*=1010...: distinct, only solution w*, moat depth d"
            check("Theorem 1, F(%d,%d): %d clauses, unique solution, moat depth exactly %d, one seed, "
                  "one critical clause per variable, b_i - a_i = d%s" % (n, d, n + 4 + d * n, d, lit),
                  got, exp)
            pairs += 1
    check("Theorem 1 constructions checked for all feasible (n,d) with n=4..9", pairs, 83)
    table = [[n + 4 + d * n if d <= n * (n - 3) // 2 else None for d in range(4)] for n in range(4, 8)]
    check("M(n,d) for n=4..7, d=0..3 from Theorem 1",
          table, [[8, 12, 16, None], [9, 14, 19, 24], [10, 16, 22, 28], [11, 18, 25, 32]])


# --------------------------------------------------------------------------- Theorem 2
def almost_regular(n, q):
    """The exchange step of Lemma 3, run until the degrees differ by at most 1."""
    trip = list(itertools.combinations(range(n), 3))
    S = set(trip[:q])
    while True:
        deg = [sum(1 for T in S if x in T) for x in range(n)]
        x = max(range(n), key=lambda v: deg[v])
        y = min(range(n), key=lambda v: deg[v])
        if deg[x] - deg[y] <= 1:
            return S, deg
        Lx = {tuple(sorted(set(T) - {x})) for T in S if x in T and y not in T}
        Ly = {tuple(sorted(set(T) - {y})) for T in S if y in T and x not in T}
        pi = sorted(Lx - Ly)[0]
        S.remove(tuple(sorted(pi + (x,))))
        S.add(tuple(sorted(pi + (y,))))


def section_theorem2():
    for n in range(4, 9):
        bad = 0
        for q in range(comb(n, 3) + 1):
            S, deg = almost_regular(n, q)
            bad += not (len(S) == q and max(deg) - min(deg) <= 1)
        check("Lemma 3, n=%d: for every q = 0..%d the exchange step ends in q triples with degrees "
              "differing by at most 1" % (n, comb(n, 3)), bad, 0)
    for n in (4, 5, 6):
        for d in range(n * (n - 3) // 2 + 1):
            D = comb(n - 1, 2) - d
            q = (n * D) // 3
            S, deg = almost_regular(n, q)
            T0 = sorted(S)[0]
            perm = list(T0) + [x for x in range(n) if x not in T0]
            inv = {perm[k]: k for k in range(n)}
            S = sorted(tuple(sorted(inv[x] for x in T)) for T in S)
            F = construction(n, d)
            present = set(F)
            add = [c for c in candidates(n) if popc(c[0]) == 1 and c not in present]
            add += [c for c in candidates(n) if popc(c[0]) == 2 and c not in present]
            add += [(bits(T), 0) for T in S if T != (0, 1, 2)]
            sizes = [len(F)]
            ok = feasible(F, n, d)
            for c in add:
                F.append(c)
                ok = ok and feasible(F, n, d)
                sizes.append(len(F))
            check("Theorem 2, n=%d d=%d: max degree %d <= D=%d, and the chain is feasible at every "
                  "size from %d to 6C(n,3)+floor(nD/3) = %d" % (n, d, max(deg), D, n + 4 + d * n,
                                                               6 * comb(n, 3) + q),
                  (max(deg) <= D, ok, sizes), (True, True,
                                               list(range(n + 4 + d * n, 6 * comb(n, 3) + q + 1))))
    for n in (4, 5):
        trip = [bits(T) for T in itertools.combinations(range(n), 3)]
        for d in range(n * (n - 3) // 2 + 1):
            D = comb(n - 1, 2) - d
            best = None
            for r in range(1, len(trip) + 1):
                for S in itertools.combinations(trip, r):
                    if all(sum(1 for T in S if T >> i & 1) <= D for i in range(n)):
                        best = r
                        break
            # all critical and moat clauses can be added (they never lower b_i - a_i)
            F = [c for c in candidates(n) if popc(c[0]) < 3]
            got = 6 * comb(n, 3) + best
            check("Theorem 2, n=%d d=%d: over all %d seed families the largest admissible one has "
                  "floor(nD/3) seeds, so the maximum size is %d" % (n, d, 2 ** len(trip) - 1,
                                                                 6 * comb(n, 3) + n * D // 3),
                  (got, len(F)), (6 * comb(n, 3) + n * D // 3, 6 * comb(n, 3)))


# --------------------------------------------------------------------------- Lemma 4
def eliminate(F, o, rule="lemma"):
    """Lemma 4 applied to an eligible vertex o; returns F' with o's index removed."""
    ob = 1 << o
    own = [c for c in F if c[0] == ob]
    ab = own[0][1]
    G = []
    for P, N in F:
        if P == ob:
            continue
        if popc(P) == 1 and N & ob:
            if P & ab:
                continue
            if rule == "lemma":
                G.append((P, ab))
            elif rule == "delete":
                continue
        else:
            G.append((P, N))
    G = list(dict.fromkeys(G))

    def squeeze(m):
        return (m & (ob - 1)) | ((m >> (o + 1)) << o)
    return [(squeeze(P), squeeze(N)) for P, N in G]


def random_configuration(rng, n):
    """A random irredundant configuration: F(n,0) plus random clauses, then redundant clauses
    removed in random order."""
    C = candidates(n)
    crit = [c for c in C if popc(c[0]) == 1]
    F = list(dict.fromkeys(construction(n, 0) + rng.sample(crit, rng.randint(0, 2 * n))
                           + rng.sample(C, rng.randint(0, n))))
    rng.shuffle(F)
    k = 0
    while k < len(F):
        G = F[:k] + F[k + 1:]
        if unique_solution(G, n):
            F = G
        else:
            k += 1
    return F


def eligible(F, n):
    supp = 0
    for P, N in F:
        if popc(P) >= 2:
            supp |= P | N
    return [o for o in range(n) if not supp >> o & 1 and sum(1 for c in F if c[0] == 1 << o) == 1]


def section_lemma4():
    rng = random.Random(20261224)
    tested = bad = caught = 0
    configs = 0
    while configs < 150:
        n = rng.randint(5, 8)
        F = random_configuration(rng, n)
        configs += 1
        for o in eligible(F, n):
            G = eliminate(F, o)

            def squeeze(m):
                return (m & ((1 << o) - 1)) | ((m >> (o + 1)) << o)
            kept = sorted((squeeze(P), squeeze(N)) for P, N in F if popc(P) > 1)
            bad += not (unique_solution(G, n - 1) and len(G) <= len(F) - 1
                        and sorted(c for c in G if popc(c[0]) > 1) == kept)
            caught += not unique_solution(eliminate(F, o, "delete"), n - 1)
            tested += 1
    check("Lemma 4 on %d (irredundant configuration, eligible vertex) pairs from 150 random "
          "configurations with n=5..8: F' is a configuration with fewer clauses and the same seeds "
          "and moat clauses" % tested, bad, 0)
    check("Lemma 4 mutation: deleting the clauses ({k},{o,z}) instead of replacing them breaks "
          "uniqueness in some of these tests", caught > 0, True)


# --------------------------------------------------------------------------- the exact search
class Completion:
    """Can critical clauses be added to fixed seeds and moat clauses so that every nonempty Z
    is covered, with every vertex having at least one critical clause and at most n + spare
    critical clauses in all?  Missing vertices may receive any critical clause, since adding
    clauses only covers more, so the search places at most n + spare clauses.  It branches on
    an uncovered Z with fewest remaining options and propagates Z with a single option."""

    def __init__(self, n):
        self.n = n
        self.opts = [(v, (1 << a) | (1 << b)) for v in range(n)
                     for a, b in itertools.combinations([x for x in range(n) if x != v], 2)]
        self.vmask = [0] * n
        for j, (v, N) in enumerate(self.opts):
            self.vmask[v] |= 1 << j
        self.zopt = [0] * (1 << n)
        for Z in range(1, 1 << n):
            o = 0
            for j, (v, N) in enumerate(self.opts):
                if Z >> v & 1 and not N & Z:
                    o |= 1 << j
            self.zopt[Z] = o

    def solve(self, seeds, moats, spare, fixed=()):
        n = self.n
        pre = covered_sets([(bits(T), 0) for T in seeds] + [(bits(Q), 1 << i) for Q, i in moats], n)
        pending = [self.zopt[Z] for Z in range(1, 1 << n) if not pre >> Z & 1]
        state = ((1 << len(self.opts)) - 1, 0, (0,) * n, spare)
        for v, N in fixed:
            state = self.take(self.opts.index((v, bits(N))), state)
        self.nodes = 0
        r = self.rec(state, pending)
        return None if r is None else [self.opts[j] for j in range(len(self.opts)) if r >> j & 1]

    def take(self, j, state):
        alive, chosen, cnt, spare = state
        v = self.opts[j][0]
        used_last = False
        if cnt[v] >= 1:
            if spare == 0:
                return None
            spare -= 1
            used_last = spare == 0
        cnt = cnt[:v] + (cnt[v] + 1,) + cnt[v + 1:]
        chosen |= 1 << j
        if used_last:
            for u in range(self.n):
                if cnt[u]:
                    alive &= ~self.vmask[u] | chosen
        elif spare == 0:
            alive &= ~self.vmask[v] | chosen
        return alive, chosen, cnt, spare

    def rec(self, state, pending):
        self.nodes += 1
        while True:
            alive, chosen = state[0], state[1]
            rest = []
            best = None
            bestc = 1 << 30
            for o in pending:
                if o & chosen:
                    continue
                a = o & alive
                c = a.bit_count()
                if c == 0:
                    return None
                rest.append(o)
                if c < bestc:
                    bestc, best = c, a
                    if c == 1:
                        break
            if bestc > 1:
                if not rest:
                    return chosen
                pending = rest
                break
            state = self.take(best.bit_length() - 1, state)
            if state is None:
                return None
        a = best
        while a:
            low = a & -a
            a ^= low
            nxt = self.take(low.bit_length() - 1, state)
            if nxt is not None:
                r = self.rec(nxt, pending)
                if r is not None:
                    return r
            state = (state[0] & ~low,) + state[1:]
        return None


def brute_force(n, seeds, moats, spare):
    """Reference: try every choice of critical clauses (one per vertex; with spare = 1 also one
    vertex with two)."""
    full_need = (1 << (1 << n)) - 2
    pre = covered_sets([(bits(T), 0) for T in seeds] + [(bits(Q), 1 << i) for Q, i in moats], n)
    per = []
    for v in range(n):
        per.append([covered_sets([(1 << v, (1 << a) | (1 << b))], n)
                    for a, b in itertools.combinations([x for x in range(n) if x != v], 2)])
    for choice in itertools.product(*per):
        m = pre
        for x in choice:
            m |= x
        if m == full_need:
            return True
    if spare:
        for v in range(n):
            for x, y in itertools.combinations(per[v], 2):
                others = per[:v] + per[v + 1:]
                for choice in itertools.product(*others):
                    m = pre | x | y
                    for z in choice:
                        m |= z
                    if m == full_need:
                        return True
    return False


def verify_completion(n, seeds, moats, spare, sol):
    crit = list(sol)
    have = {v for v, N in crit}
    for v in range(n):
        if v not in have:
            crit.append((v, bits([x for x in range(n) if x != v][:2])))
    F = [(bits(T), 0) for T in seeds] + [(bits(Q), 1 << i) for Q, i in moats]
    F += [(1 << v, N) for v, N in crit]
    return unique_solution(F, n) and len(crit) <= n + spare


def c_classes():
    """Three distinct triples with empty common intersection, up to isomorphism, by the sizes
    of the six Venn regions (a complete invariant up to permuting the triples)."""
    regions = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]
    seen, out = set(), []
    for cnt in itertools.product(range(4), repeat=6):
        if [sum(cnt[r] for r in range(6) if s in regions[r]) for s in range(3)] != [3, 3, 3]:
            continue
        if 3 in cnt[3:]:
            continue
        key = venn_key_from_counts(cnt, regions)
        if key in seen:
            continue
        seen.add(key)
        T, v = [[], [], []], 0
        for r in range(6):
            for _ in range(key[r]):
                for s in regions[r]:
                    T[s].append(v)
                v += 1
        out.append((v, [tuple(t) for t in T]))
    return out


def venn_key_from_counts(cnt, regions):
    keys = []
    for perm in itertools.permutations(range(3)):
        new = [0] * 6
        for r in range(6):
            new[regions.index(tuple(sorted(perm[s] for s in regions[r])))] = cnt[r]
        keys.append(tuple(new))
    return min(keys)


def venn_key(T):
    regions = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]
    sets = [set(t) for t in T]
    cnt = []
    for r in regions:
        inside = set.intersection(*[sets[s] for s in r])
        outside = set().union(*[sets[s] for s in range(3) if s not in r])
        cnt.append(len(inside - outside))
    return venn_key_from_counts(cnt, regions)


C_CLASSES = [[(0, 1, 2), (0, 1, 3), (2, 3, 4)], [(0, 1, 2), (0, 1, 3), (2, 4, 5)],
             [(0, 1, 2), (0, 1, 3), (4, 5, 6)], [(0, 1, 2), (0, 3, 4), (1, 3, 5)],
             [(0, 1, 2), (0, 3, 4), (1, 5, 6)], [(0, 1, 2), (0, 3, 4), (5, 6, 7)],
             [(0, 1, 2), (3, 4, 5), (6, 7, 8)]]


def base_rows():
    rows = []
    for n in (5, 6, 7):
        for Q in itertools.combinations(range(1, n), 2):
            if set(range(5)) | set(Q) == set(range(n)):
                rows.append(("A", n, [(0, 1, 2), (0, 3, 4)], [(Q, 0)], 0))
    rows.append(("B0", 6, [(0, 1, 2), (3, 4, 5)], [], 0))
    for n in (6, 7):
        rows.append(("B1", n, [(0, 1, 2), (3, 4, 5)], [], 1))
    for n in (6, 7, 8, 9):
        for S in itertools.combinations(range(n), 3):
            if set(range(6)) | set(S) == set(range(n)):
                for i in S:
                    rows.append(("B2", n, [(0, 1, 2), (3, 4, 5)],
                                 [(tuple(x for x in S if x != i), i)], 0))
    for T in C_CLASSES:
        rows.append(("C", len(set().union(*T)), T, [], 0))
    return rows


def section_search_validation(solvers):
    rng = random.Random(7)
    agree = feasible_found = total = 0
    for trial in range(60):
        n = 5
        spare = 1 if trial % 3 == 0 else 0
        trip = list(itertools.combinations(range(n), 3))
        seeds = rng.sample(trip, rng.randint(1, 3))
        moats = rng.sample([(Q, i) for i in range(n)
                            for Q in itertools.combinations([x for x in range(n) if x != i], 2)],
                           rng.randint(0, 8))
        sol = solvers[n].solve(seeds, moats, spare)
        ref = brute_force(n, seeds, moats, spare)
        ok = (sol is not None) == ref and (sol is None or verify_completion(n, seeds, moats, spare, sol))
        agree += ok
        feasible_found += ref
        total += 1
    check("exact search agrees with brute force on 60 random seed and moat configurations with n=5 "
          "(%d solvable, %d not; solutions verified)" % (feasible_found, total - feasible_found),
          agree, total)
    found = 0
    for n in range(5, 10):
        seeds, moats = [(0, 1, 2)], [((1, 2), 0), ((0, 2), 1), ((0, 1), 2)]
        sol = solvers[n].solve(seeds, moats, 0)
        found += sol is not None and verify_completion(n, seeds, moats, 0, sol)
    check("exact search completes the seed {0,1,2} with its three moat clauses for n=5..9 "
          "(Theorem 1 with d=0)", found, 5)
    rows = [r for r in base_rows() if r[1] <= 6 and r[4] == 0]
    sample = [r for r in rows if r[0] != "B2"] + [r for r in rows if r[0] == "B2"][::10]
    res = [(solvers[n].solve(seeds, moats, 0) is None, not brute_force(n, seeds, moats, 0))
           for name, n, seeds, moats, spare in sample]
    check("exact search and brute force agree (infeasible) on the %d base rows with at most 6 "
          "variables outside case B2 and on every tenth B2 row with 6 variables (%d rows)"
          % (len([r for r in rows if r[0] != "B2"]), len(sample)), res, [(True, True)] * len(sample))


def automorphisms_fixing_0():
    blocks = [(0, 1, 2), (3, 4, 5), (6, 7, 8)]
    out = []
    for bp in itertools.permutations(range(3)):
        for p0 in itertools.permutations(range(3)):
            for p1 in itertools.permutations(range(3)):
                for p2 in itertools.permutations(range(3)):
                    ps = (p0, p1, p2)
                    g = [0] * 9
                    for b in range(3):
                        for k in range(3):
                            g[blocks[b][k]] = blocks[bp[b]][ps[b][k]]
                    if g[0] == 0:
                        out.append(g)
    return out


def section_theorem3(solvers):
    rows = base_rows()
    names = {}
    for r in rows:
        names[r[0]] = names.get(r[0], 0) + 1
    check("Theorem 3 base rows: 11 in case A, 1 in B0, 2 in B1, 126 in B2, 7 in C (147 in all)",
          (names, len(rows)), ({"A": 11, "B0": 1, "B1": 2, "B2": 126, "C": 7}, 147))
    listed = C_CLASSES
    check("case C: the seven classes C0..C6 listed in the note are pairwise non-isomorphic and are "
          "all classes of three distinct triples with empty common intersection",
          sorted(venn_key(T) for T in listed) == sorted(venn_key(T) for n, T in c_classes())
          and len({venn_key(T) for T in listed}) == 7, True)
    by_case = {}
    for name, n, seeds, moats, spare in rows:
        if name == "C" and n == 9:
            continue
        sol = solvers[n].solve(seeds, moats, spare)
        by_case.setdefault((name, n), []).append(sol is None)
    for (name, n), res in sorted(by_case.items()):
        check("Theorem 3 base claim, case %s on %d vertices: all %d rows admit no critical clauses "
              "covering every nonempty set" % (name, n, len(res)), all(res), True)
    stab = automorphisms_fixing_0()
    reps = [(1, 2), (1, 3), (3, 4), (3, 6)]
    reached = set()
    for g in stab:
        for a, b in reps:
            reached.add(tuple(sorted((g[a], g[b]))))
    check("case C6: the automorphisms of {012,345,678} fixing vertex 0 (%d of them) map the pairs "
          "12, 13, 34, 36 onto all 28 pairs avoiding 0" % len(stab),
          (len(stab), len(reached)), (144, 28))
    res = [solvers[9].solve(listed[6], [], 0, fixed=[(0, N0)]) is None for N0 in reps]
    check("Theorem 3 base claim, case C6 on 9 vertices: no completion with the critical clause of "
          "vertex 0 equal to ({0},{1,2}), ({0},{1,3}), ({0},{3,4}) or ({0},{3,6})", res, [True] * 4)


# --------------------------------------------------------------------------- base claim
# Counting certificates for the base rows of Theorem 3 (Section 9.4 and the appendix of the
# note). A family is written as the flip sets it contains, each as its digits, with "*2" for
# weight 2. Keys: "A Q" (case A with moat clause (Q, {0})), "B2 Q i" (case B2 with moat clause
# (Q, {i})), "C T1 T2 T3" (case C with these seeds).
CERTIFICATES = {
    "A 15":
        "12 013 023 014 024 34 1234 0135 0235 0145 0245 2345",
    "A 25":
        "12 013 023 014 024 34 1234 0135 0235 0145 0245 1345",
    "A 35":
        "12 013 023 014 024 34 1234 0135 0235 0145 0245 1245",
    "A 45":
        "12 013 023 014 024 34 1234 125 0135 0235 0145 0245",
    "B2 12 0":
        "134 0134*2 234 0234*2 135 0135*2 235 0235*2 145 0145*2 245 0245*2",
    "B2 16 0":
        "12 0134 0234 1234 0135 0235 1235 0145 0245 01346*2 02346*2 01356*2 02356*2 "
        "01456*2 2456*2",
    "B2 26 0":
        "12 0134 0234 1234 0135 0235 1235 0145 0245 1346 01346 02346*2 1356 01356 "
        "02356*2 01456*2 02456*2",
    "B2 36 0":
        "1234 0135 0245 01346 02346 1256 02356 01456",
    "B2 46 0":
        "0235 1245 1236 01346 02346 01356 01456 02456",
    "B2 56 0":
        "0135 1245 1236 01346 02346 02356 01456 02456",
    "B2 67 0":
        "12 0234 0135 0245 01346 12346 1256 02356 01456 01347 12347 02357 12357 01457 "
        "013467 023467*2 013567*2 023567 014567 024567*2",
    "B2 02 1":
        "034 0134*2 234 1234*2 035 0135*2 235 1235*2 045 0145*2 245 1245*2",
    "B2 06 1":
        "02 0134 0234 1234 025 0135 1235 0145 1245 01346*2 12346*2 01356*2 2356 12356 "
        "01456*2 2456 12456",
    "B2 26 1":
        "02 0134 0234 1234 025 0135 1235 0145 1245 0346 01346 12346*2 0356 01356 "
        "12356*2 01456*2 12456*2",
    "B2 36 1":
        "023 1245 01346 12346 01356 12356 01456 02456",
    "B2 46 1":
        "0134 1235 0245 12346 01356 02356 01456 12456",
    "B2 56 1":
        "0134 1235 0245 02346 12346 01356 01456 12456",
    "B2 67 1":
        "02 0134 0135 1245 02346 12346 0256 12356 01456 0237 12347 12357 01457 02457 "
        "013467*2 123467 013567*2 123567 014567 124567*2",
    "B2 01 2":
        "034 134 0234*2 1234*2 035 135 0235*2 1235*2 045 145 0245*2 1245*2",
    "B2 06 2":
        "01 0134 0234 1234 0135 0235 1235 0245 1245 1346 02346*2 12346 1356 02356*2 "
        "12356 02456*2 12456*2",
    "B2 16 2":
        "01 0134 0234 1234 0235 1235 0145 0245 1245 0346 02346 12346*2 0356 02356 "
        "12356*2 02456*2 12456*2",
    "B2 36 2":
        "1234 0135 0245 02346 02356 12356 01456 12456",
    "B2 46 2":
        "0134 1235 0245 02346 12346 0156 02356 12456",
    "B2 56 2":
        "0135 1245 0146 02346 12346 02356 12356 02456",
    "B2 67 2":
        "0234 0135 0235 1245 01346 12346 12356 01456 02456 01347 12347 12357 01457 "
        "02457 023467*2 123467 023567*2 123567 024567 124567*2",
    "B2 06 3":
        "0134 0245 02346 12346 01356 02356 12356 1456",
    "B2 16 3":
        "0134 0235 1245 02346 12346 01356 12356 0456",
    "B2 26 3":
        "0235 1245 01346 02346 12346 01356 12356 0456",
    "B2 45 3":
        "014 024 124 0134*2 0234*2 1234*2 015 025 125 0135*2 0235*2 1235*2",
    "B2 46 3":
        "0134 0234 1234 0135 0235 1235 45 045 1245 01346*2 02346*2 12346*2 1256 01356*2 "
        "02356*2 12356",
    "B2 56 3":
        "0134 0234 1234 0135 0235 1235 45 045 1245 0146 1246 01346 02346*2 12346 "
        "01356*2 02356*2 12356*2",
    "B2 67 3":
        "0134 0235 1235 45 02346 12346 01356 01456 2456 02347 12347 01357 01457 2457 "
        "013467*2 023467 123467 013567 023567*2 123567*2",
    "B2 06 4":
        "0235 0145 01346 02346 12346 12356 02456 12456",
    "B2 16 4":
        "0134 1235 02346 12346 02356 01456 02456 12456",
    "B2 26 4":
        "1234 0235 0145 01346 02346 01356 02456 12456",
    "B2 35 4":
        "013 023 123 0134*2 0234*2 1234*2 015 025 125 0145*2 0245*2 1245*2",
    "B2 36 4":
        "0134 0234 1234 0135 0235 1235 0145 0245 1245 01346*2 02346*2 12346*2 1256*2 "
        "01456*2 02456*2",
    "B2 56 4":
        "0134 0234 1234 35 0135 1235 0145 0245 1245 0236*2 01346*2 12346*2 01456*2 "
        "02456*2 12456*2",
    "B2 67 4":
        "0134 0234 0135 1245 12346 02356 12356 01456 02456 12347 02357 12357 01457 "
        "02457 013467*2 023467*2 123467 014567 024567 124567*2",
    "B2 06 5":
        "0134 1235 2346 01356 02356 01456 02456 12456",
    "B2 16 5":
        "1234 0235 0145 0346 01356 12356 02456 12456",
    "B2 26 5":
        "1234 0235 01346 01356 12356 01456 02456 12456",
    "B2 34 5":
        "013 023 123 014 024 124 0135*2 0235*2 1235*2 0145*2 0245*2 1245*2",
    "B2 36 5":
        "34 0134 0234 0135 0235 1235 0145 0245 1245 1246*2 01356*2 02356*2 12356*2 "
        "01456*2 02456*2",
    "B2 46 5":
        "34 134 0234 0135 0235 1235 0145 0245 1245 0136 0236 01356 02356 12356*2 "
        "01456*2 02456*2 12456*2",
    "B2 67 5":
        "34 0135 0235 1245 02346 12346 12356 01456 02456 0347 12347 12357 01457 02457 "
        "013567*2 023567*2 123567 014567 024567 124567*2",
    "B2 78 6":
        "12346 02356 01456 01347 12357 023467 013567 024567 124567 12358 013468 023468 "
        "013568 024568 124568 0134678 0234678 1234678*2 0235678*2 1235678 0145678*2 "
        "0245678 1245678",
    "B2 68 7":
        "014 135 0235 02346 12456 123467 013567 024567 12348 02458 023478 013578 124578 "
        "0134678*2 0234678 1234678 0235678*2 1235678*2 0145678*2 0245678 1245678",
    "C 012 034 135":
        "013 1234 125 0235 0145 0245 345",
    "C 012 013 456":
        "23 014 015 0245 1245 0345 1345 02345 12345 016 0246 1246 0346 1346 02346 12346 "
        "0256 1256 0356 1356 02356 12356",
    "C 012 034 156":
        "023 024 34 125 0135 0145 12345 126 0136 0146 12346 56 02356 02456 23456",
    "B2 67 8":
        "0234 025 145 01346 12356 12347 01357 02458 123468 013568 013478 123578 0134678 "
        "0234678*2 1234678 0135678 0235678*2 1235678 0145678*2 0245678 1245678*2",
}

ROW10_CERTIFICATES = {
    "01":
        "12 014 34 0135 0235 0245 12345 1236 0246 01356 02356 01456",
    "02":
        "014 34 125 0135 0235 0245 12345 126 01356 02356 01456 02456",
    "03":
        "12 014 024 0135 0235 345 12345 1346 01356 02356 01456 02456",
    "04":
        "12 0135 0235 0145 0245 345 12345 0136 2346 02356 01456 02456",
    "06":
        "12*2 34*2 0135 0235 0145 0245 126 346 01356*2 02356*2 01456*2 02456*2",
    "12":
        "12 023 34 0135 0145 0245 12345 0246 12346 01356 02356 01456",
    "13":
        "125 345 0136 0246 12346 02356 01456",
    "14":
        "125 345 0236 0146 12346 01356 02456",
    "16":
        "023 024 34 125 0135 0145 12345 1236 0146 01356 02356 02456",
    "23":
        "125 345 0236 0146 12346 01356 02456",
    "24":
        "125 345 0136 12346 02356 01456 02456",
    "26":
        "013 014 34 125 0235 0245 12345 0236 1246 01356 01456 02456",
    "34":
        "12 34 0135 0235 0145 0245 12345 12346 01356 02356 01456 02456",
    "36":
        "12 014 024 0135 0235 345 12345 0236 1346 01356 01456 02456",
    "46":
        "12 013 023 0145 0245 345 12345 0246 1346 01356 02356 01456",
}

C5_CERTIFICATES = [
    ({0: ["12"]},
        "023 014 1234 02356 01456 123456 01357 02457 123457 1267 01367 02467 3467"),
    ({0: ["15"]},
        "01 05 01356 02356 01456 02456 123456*2 02357 12357 02457 12457 13457 01367 "
        "01467 12467 23467"),
    ({0: ["56"]},
        "06 1256 3456 01357 02457 123457 02367 01467 123467"),
    ({0: ["13"], 2: ["13", "14", "15", "16", "17", "34", "35", "36", "37", "01", "03"]},
        "01 12*2 03*2 123 014 34*2 01356 01456 123456*2 01357 02357 01457 123457*2 "
        "01367 02367 01467 123467*2"),
    ({0: ["13"], 2: ["04"]},
        "013 124 0146 02356 01456 123456*2 01357 02357 01457 12457 23457 01367 02367 "
        "123467*2"),
    ({0: ["13"], 2: ["05"]},
        "34 125 0235 256 01356*2 01456 123456*2 01357 01457*2 23457 123457 02367*2 "
        "13467*2"),
    ({0: ["13"], 2: ["45"]},
        "013 1234 02356 01456 123456 1257 02357 01457 3457 01367 123467"),
    ({0: ["13"], 2: ["56"]},
        "013 34 0235 0145 126 02356 01456 123456 01357 12457 123457 01367 02367 01467 "
        "23467 123467"),
]


def parse_family(text):
    fam = []
    for tok in text.split():
        z, _, w = tok.partition("*")
        fam.append((bits(int(c) for c in z), int(w) if w else 1))
    return fam


def open_sets(n, seeds, moats):
    """Nonempty flip sets covered by no seed and no moat clause, from the definition."""
    out = set()
    for Z in range(1, 1 << n):
        if any(Z & bits(T) == bits(T) for T in seeds):
            continue
        if any(Z & bits(Q) == bits(Q) and not Z >> i & 1 for Q, i in moats):
            continue
        out.add(Z)
    return out


def pair_masks(vertices):
    return [bits(p) for p in itertools.combinations(vertices, 2)]


def certificate_holds(n, seeds, moats, fam, allowed=None):
    """Lemma 7 (counting): positive weights on open sets whose total exceeds the sum over v of
    the largest weight that one critical clause ({v}, N) with N allowed for v can cover."""
    opens = open_sets(n, seeds, moats)
    if not all(Z in opens and w > 0 for Z, w in fam):
        return False
    total = sum(w for Z, w in fam)
    cap = 0
    for v in range(n):
        Ns = allowed[v] if allowed and v in allowed else pair_masks([x for x in range(n) if x != v])
        cap += max(sum(w for Z, w in fam if Z >> v & 1 and not Z & N) for N in Ns)
    return total > cap


def forced_pairs(n, seeds, moats):
    """Number of 2-sets X with V - X open (Lemma 6)."""
    opens = open_sets(n, seeds, moats)
    full = (1 << n) - 1
    return sum(1 for X in pair_masks(range(n)) if full & ~X in opens)


def row_key(name, n, seeds, moats):
    if name == "A":
        return "A " + "".join(map(str, moats[0][0]))
    if name == "B2":
        (Q, i), = moats
        return "B2 %s %d" % ("".join(map(str, Q)), i)
    return name + " " + " ".join("".join(map(str, T)) for T in seeds)


def section_base_claim():
    rows = base_rows()
    killed, rest, formula_ok, b2_survivors_ok = {}, [], True, True
    for name, n, seeds, moats, spare in rows:
        f = forced_pairs(n, seeds, moats)
        if name == "A":
            formula_ok &= f == 6
        elif name in ("B0", "B1"):
            formula_ok &= f == 9
        elif name == "B2":
            (Q, i), = moats
            other = (3, 4, 5) if i < 3 else (0, 1, 2)
            formula_ok &= f == (9 if i >= 6 else 6 + len(set(Q) & set(other)))
        if f > n + spare:
            killed.setdefault(name, []).append(row_key(name, n, seeds, moats))
        else:
            rest.append((name, n, seeds, moats, spare))
            if name == "B2":
                (Q, i), = moats
                b2_survivors_ok &= (set(Q) | {i} in ({0, 1, 2}, {3, 4, 5}) if n == 6
                                    else i < 6 if n in (7, 8) else True)
    check("Lemma 6 counts: 6 sets X in every row of case A, 9 in B0 and B1, and in B2 9 if i is "
          "a new vertex and 6 + |Q meet T'| otherwise (T' the seed avoiding i)", formula_ok, True)
    check("Lemma 6 excludes 92 rows: case A with |V| = 5 (6), B0, both B1 rows, 81 rows of B2, "
          "C0 and C1",
          (sum(len(v) for v in killed.values()), {k: len(v) for k, v in killed.items()},
           killed["C"]),
          (92, {"A": 6, "B0": 1, "B1": 2, "B2": 81, "C": 2}, ["C 012 013 234", "C 012 013 245"]))
    n_b2 = {}
    for name, n, seeds, moats, spare in rest:
        if name == "B2":
            n_b2[n] = n_b2.get(n, 0) + 1
    check("the 45 rows of B2 left by Lemma 6: Q + i a seed (|V| = 6), i in {0..5} (|V| = 7, 8), "
          "all three rows with |V| = 9", (b2_survivors_ok, n_b2), (True, {6: 6, 7: 30, 8: 6, 9: 3}))
    special = {"A 56", "C 012 034 567", "C 012 345 678"}
    need = {row_key(*r[:4]) for r in rest} - special
    check("the rows left by Lemma 6 are the 52 rows with a certificate, the row A with Q = {5,6}, "
          "C5 and C6", (len(rest), need == set(CERTIFICATES), len(CERTIFICATES)), (55, True, 52))
    good = 0
    for name, n, seeds, moats, spare in rest:
        key = row_key(name, n, seeds, moats)
        if key in CERTIFICATES:
            good += certificate_holds(n, seeds, moats, parse_family(CERTIFICATES[key]))
    check("Lemma 7: each of the 52 certificates is a family of open sets with positive weights "
          "whose total weight exceeds its capacity", good, 52)
    # the row A with Q = {5,6}: one certificate for each choice of N_5
    n, seeds, moats = 7, [(0, 1, 2), (0, 3, 4)], [((5, 6), 0)]
    branches = {bits(int(c) for c in k): parse_family(v) for k, v in ROW10_CERTIFICATES.items()}
    ok = sum(certificate_holds(n, seeds, moats, fam, {5: [N5]}) for N5, fam in branches.items())
    check("row A with Q = {5,6}: the 15 certificates cover every choice of N_5 and each exceeds "
          "its capacity when N_5 is fixed",
          (set(branches) == set(pair_masks([0, 1, 2, 3, 4, 6])), ok), (True, 15))
    check("row A with Q = {5,6}: with N_5 free, none of the 15 families exceeds its capacity",
          sum(certificate_holds(n, seeds, moats, fam) for fam in branches.values()), 0)
    # the row C5
    n, seeds = 8, C_CLASSES[5]
    sigma = {5: 6, 6: 7, 7: 5}

    def sig_allowed(v):
        out = []
        for p in itertools.combinations([x for x in range(n) if x != v], 2):
            if v in sigma and any(u in sigma and u != sigma[v] for u in p):
                continue
            out.append(bits(p))
        return out
    allowed = {v: sig_allowed(v) for v in range(n)}
    gens = [{1: 2, 2: 1}, {3: 4, 4: 3}, {1: 3, 3: 1, 2: 4, 4: 2}, {5: 6, 6: 7, 7: 5}]

    def image(g, mask):
        return bits(g.get(x, x) for x in range(n) if mask >> x & 1)
    seed_masks = sorted(bits(T) for T in seeds)
    gens_ok = all(sorted(image(g, s) for s in seed_masks) == seed_masks
                  and sorted(image(g, N) for N in allowed[v]) == sorted(allowed[g.get(v, v)])
                  for g in gens for v in range(n))
    check("row C5: the permutations (1 2), (3 4), (1 3)(2 4), (5 6 7) preserve the seeds and map "
          "the choices allowed by Lemma 8 at v onto those at the image of v", gens_ok, True)

    def orbit(mask, gs):
        seen, todo = {mask}, [mask]
        while todo:
            x = todo.pop()
            for g in gs:
                y = image(g, x)
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
        return seen
    cover0 = set()
    for r in ("13", "12", "15", "56"):
        cover0 |= orbit(bits(int(c) for c in r), gens)
    rot = [gens[3]]
    meets13 = [N for N in allowed[2] if N & bits((1, 3))]
    cover2 = set(meets13)
    for r in ("04", "05", "45", "56"):
        cover2 |= orbit(bits(int(c) for c in r), rot)
    check("row C5: the orbits of N_0 = 13, 12, 15, 56 cover all 21 choices of N_0; for N_0 = 13 "
          "the 11 choices of N_2 meeting {1,3} and the (5 6 7)-orbits of 04, 05, 45, 56 cover all "
          "21 choices of N_2",
          (cover0 == set(allowed[0]), len(meets13), cover2 == set(allowed[2]),
           image(rot[0], bits((1, 3)))), (True, 11, True, bits((1, 3))))
    branch_masks, ok = [], 0
    for restr, text in C5_CERTIFICATES:
        al = dict(allowed)
        for v, Ns in restr.items():
            al[v] = [bits(int(c) for c in N) for N in Ns]
        branch_masks.append({v: sorted(al[v]) for v in restr})
        ok += certificate_holds(n, seeds, [], parse_family(text), al)
    expect = [{0: [bits((1, 2))]}, {0: [bits((1, 5))]}, {0: [bits((5, 6))]},
              {0: [bits((1, 3))], 2: sorted(meets13)}] + [
        {0: [bits((1, 3))], 2: [bits(int(c) for c in r)]} for r in ("04", "05", "45", "56")]
    check("row C5: the 8 certificates are for exactly these branches and each exceeds its "
          "capacity under Lemma 8 and the branch", (branch_masks == expect, ok), (True, 8))
    check("row C5: under Lemma 8 alone, without the branch, none of the 8 families exceeds its "
          "capacity", sum(certificate_holds(n, seeds, [], parse_family(t), allowed)
                          for r, t in C5_CERTIFICATES), 0)
    fams = [parse_family(t) for t in CERTIFICATES.values()]
    fams += [parse_family(t) for t in ROW10_CERTIFICATES.values()]
    fams += [parse_family(t) for r, t in C5_CERTIFICATES]
    check("the 75 certificates have at most 23 sets each and weights at most 2",
          (len(fams), max(len(f) for f in fams), max(w for f in fams for Z, w in f)), (75, 23, 2))
    res = []
    for n in (5, 6, 7):
        seeds, moats = [(0, 1, 2)], [((1, 2), 0), ((0, 2), 1), ((0, 1), 2)]
        res.append(certificate_holds(n, seeds, moats, [(Z, 1) for Z in open_sets(n, seeds, moats)]))
    check("control: for the completable row with the seed {0,1,2} and its three moat clauses "
          "(n = 5, 6, 7) the family of all open sets does not exceed its capacity", res, [False] * 3)


def section_u_direct(solvers):
    """U(n) >= n+4 for n = 4..7 without Lemma 4 or the case analysis: every configuration with at
    most n+3 clauses has a seed, which may be relabelled to {0,1,2}; with a seeds and t moat
    clauses at most 3 - a - t critical clauses beyond one per vertex remain."""
    for n in (4, 5, 6, 7):
        trip = [T for T in itertools.combinations(range(n), 3) if T != (0, 1, 2)]
        moat_all = [(Q, i) for i in range(n)
                    for Q in itertools.combinations([x for x in range(n) if x != i], 2)]
        count = found = 0
        for extra_seeds in range(0, 3):
            for S in itertools.combinations(trip, extra_seeds):
                seeds = [(0, 1, 2)] + list(S)
                for t in range(0, 3 - len(seeds) + 1):
                    for M in itertools.combinations(moat_all, t):
                        spare = 3 - len(seeds) - t
                        count += 1
                        if solvers[n].solve(seeds, list(M), spare) is not None:
                            found += 1
        check("U(%d) >= %d: none of the %d choices of seeds, moat clauses and spare critical "
              "clauses with at most n+3 clauses can be completed" % (n, n + 4, count), found, 0)
    check("U(4), U(5), U(6), U(7) = 8, 9, 10, 11 with Theorem 1 (d = 0)",
          [len(construction(n, 0)) for n in (4, 5, 6, 7)]
          + [unique_solution(construction(n, 0), n) for n in (4, 5, 6, 7)],
          [8, 9, 10, 11, True, True, True, True])


# --------------------------------------------------------------------------- Section 3, Prop. 5
def phi32():
    """Phi_32 of Section 38.29.1 in the book's coordinates y_i(w) = ((w xor 21) >> i) & 1.
    A literal (i, s) is true when y_i = s (s = 1 positive, s = 0 negated)."""
    cl = [((0, 1), (2, 1), (4, 1)), ((1, 1), (3, 1), (5, 1))]
    for i in range(6):
        cl.append(((i, 0), ((i + 1) % 6, 1), ((i + 2) % 6, 1)))
        cl.append(((i, 0), ((i + 3) % 6, 1), ((i + 4) % 6, 1)))
    for i in range(6):
        cl.append(((i, 0), ((i + 1) % 6, 0), ((i + 2) % 6, 1)))
        cl.append(((i, 0), ((i + 2) % 6, 0), ((i + 1) % 6, 1)))
        cl.append(((i, 0), ((i + 3) % 6, 0), ((i + 1) % 6, 1)))
    return cl


def score(clauses, w):
    y = w ^ 21
    return sum(1 for cl in clauses if any((y >> i & 1) == s for i, s in cl))


def pn(cl):
    """At w* = 42 every y_i is 1, so P = positive literals and N = negated ones."""
    return (bits(i for i, s in cl if s == 1), bits(i for i, s in cl if s == 0))


def section_book():
    phi = phi32()
    nb = [21 ^ (1 << i) for i in range(6)]
    sc = [score(phi, w) for w in range(64)]
    check("Phi_32: 32 distinct clauses on three distinct variables; 32/32 only at w=42; 21 scores "
          "30/32 and its neighbours 20, 23, 17, 29, 5, 53 score 29/32",
          (len({frozenset(c) for c in phi}), all(len({i for i, s in c}) == 3 for c in phi),
           [w for w in range(64) if sc[w] == 32], sc[21], sorted(nb), [sc[v] for v in nb]),
          (32, True, [42], 30, [5, 17, 20, 23, 29, 53], [29] * 6))
    F = [pn(c) for c in phi]
    t, a, b, crit = profile(F, 6)
    check("Phi_32 in the coordinates of Section 2: 18 critical clauses, 12 moat clauses, 2 seeds; "
          "a_i = 1 and b_i = 2 for all i, so f(21) = 2, f(neighbour) = 3, depth 1",
          (t, a, b, unique_solution(F, 6), depth(F, 6), f_value(F, 63)),
          ([18, 12, 2], [1] * 6, [2] * 6, True, 1, 2))
    check("Phi_32 has 2 * M(6,1) = 2 * 16 clauses, and U(6) = 10", (len(phi), 6 + 4 + 6, 6 + 4),
          (32, 16, 10))
    sub16 = [((0, 1), (2, 1), (4, 1)),
             ((0, 0), (1, 1), (2, 1)), ((0, 0), (3, 1), (4, 1)), ((1, 0), (2, 1), (3, 1)),
             ((2, 0), (3, 1), (4, 1)), ((2, 0), (5, 1), (0, 1)), ((3, 0), (4, 1), (5, 1)),
             ((4, 0), (5, 1), (0, 1)), ((4, 0), (1, 1), (2, 1)), ((5, 0), (0, 1), (1, 1))]
    sub16 += [((i, 0), ((i + 1) % 6, 0), ((i + 2) % 6, 1)) for i in range(5)] + [((0, 0), (2, 0), (1, 1))]
    S32 = {frozenset(c) for c in phi}
    G = [pn(c) for c in sub16]
    t, a, b, crit = profile(G, 6)
    sc16 = [score(sub16, w) for w in range(64)]
    minimal = all(not feasible(G[:k] + G[k + 1:], 6, 1) for k in range(16))
    check("Phi_16: 16 clauses of Phi_32, (6,1)-feasible, 16/16 only at 42, 21 at 15/16, all six "
          "neighbours at 14/16; one seed, one critical clause per variable, b_i = 1 + [i in {0,2,4}]; "
          "no clause can be dropped",
          (len(sub16), all(frozenset(c) in S32 for c in sub16), feasible(G, 6, 1),
           [w for w in range(64) if sc16[w] == 16], sc16[21], [sc16[v] for v in nb], t[2], crit,
           [b[i] for i in range(6)], minimal),
          (16, True, True, [42], 15, [14] * 6, 1, [1] * 6, [2, 1, 2, 1, 2, 1], True))
    cyc20 = phi[:14] + [c for c in phi[14:] if c[1][0] == (c[0][0] + 3) % 6]
    G = [pn(c) for c in cyc20]
    rot = {frozenset(((i + 1) % 6, s) for i, s in c) for c in cyc20}
    sc20 = [score(cyc20, w) for w in range(64)]
    dropped = [c for c in phi if c not in cyc20]
    check("Phi_20: the seeds, the 12 moat clauses and the 6 clauses (not y_i or not y_(i+3) or "
          "y_(i+1)); invariant under i -> i+1, (6,1)-feasible, 20/20 only at 42, 21 at 18/20, "
          "neighbours at 17/20; the 12 dropped clauses are all two-negative",
          (len(cyc20), rot == {frozenset(c) for c in cyc20}, feasible(G, 6, 1),
           [w for w in range(64) if sc20[w] == 20], sc20[21], [sc20[v] for v in nb],
           len(dropped), all(sum(1 for i, s in c if s == 0) == 2 for c in dropped)),
          (20, True, True, [42], 18, [17] * 6, 12, True))


def rotate(c, r):
    P, N = c
    f = lambda m: bits((i + r) % 6 for i in range(6) if m >> i & 1)
    return (f(P), f(N))


def section_cyclic():
    orbits, seen = [], set()
    for c in candidates(6):
        if c not in seen:
            o = sorted({rotate(c, r) for r in range(6)})
            seen |= set(o)
            orbits.append(o)
    kinds = {k: sorted(len(o) for o in orbits if popc(o[0][0]) == k) for k in (1, 2, 3)}
    one_each = all(sorted(N for P, N in o) == [1 << i for i in range(6)]
                   for o in orbits if popc(o[0][0]) == 2)
    check("Z/6 orbits: 10 critical orbits and 10 moat orbits of size 6, each moat orbit with one "
          "clause N={i} for each i; seed orbits of sizes 2, 6, 6, 6",
          (kinds, one_each), ({1: [6] * 10, 2: [6] * 10, 3: [2, 6, 6, 6]}, True))
    O1 = sorted({rotate((bits([1]), bits([0, 2])), r) for r in range(6)})
    seeds = [(bits([0, 2, 4]), 0), (bits([1, 3, 5]), 0)]
    R1 = sorted({rotate((bits([1, 2]), bits([0])), r) for r in range(6)})
    others = [o for o in orbits if popc(o[0][0]) == 2 and o != R1]
    res = []
    for d in range(10):
        F = O1 + seeds + R1 + [c for o in others[:d] for c in o]
        res.append((len(F), unique_solution(F, 6), depth(F, 6)))
    check("Proposition 5 construction: for d = 0..9 a rotation-invariant (6,d)-feasible formula with "
          "14+6d clauses and depth exactly d", res, [(14 + 6 * d, True, d) for d in range(10)])
    # every invariant formula: depth = (number of moat orbits) - a_i, and a_i >= 1
    best = max(10 - (sum(len(o) for o in S) // 2)
               for k in range(1, 5)
               for S in itertools.combinations([o for o in orbits if popc(o[0][0]) == 3], k))
    check("rotation-invariant formulas have depth at most 10 - 1 = 9", best, 9)
    # exhaustive minimum over orbit unions for d = 0..3
    full_need = (1 << 64) - 2
    data = []
    for o in orbits:
        k = popc(o[0][0])
        a_i = len(o) // 2 if k == 3 else 0
        data.append((len(o), covered_sets(o, 6), (1 if k == 2 else 0) - a_i, k == 3))
    small = [x for x in data if x[0] == 2]
    big = [x for x in data if x[0] == 6]
    for d in range(4):
        limit = 13 + 6 * d
        count = found = 0
        for use_small in (0, 1):
            base = small if use_small else []
            room = limit - 2 * use_small
            for k in range(room // 6 + 1):
                for S in itertools.combinations(big, k):
                    U = base + list(S)
                    count += 1
                    cov = 0
                    for x in U:
                        cov |= x[1]
                    if cov == full_need and sum(x[2] for x in U) >= d:
                        found += 1
        check("Proposition 5, d=%d: none of the %d rotation-invariant formulas with at most %d "
              "clauses is (6,%d)-feasible" % (d, count, limit, d), found, 0)


if __name__ == "__main__":
    section_lemmas()
    section_theorem1()
    section_theorem2()
    section_lemma4()
    solvers = {n: Completion(n) for n in range(4, 10)}
    section_search_validation(solvers)
    section_base_claim()
    section_theorem3(solvers)
    section_u_direct(solvers)
    section_book()
    section_cyclic()
    print("%d checks, %d failures" % (CHECKS[0], CHECKS[1]))
    sys.exit(1 if CHECKS[1] else 0)
