#!/usr/bin/env python3
"""Independent numeric audit of section 38.65 (Chair7 stress Hamiltonians, cooling,
L2 dilution, horizon bandwidth, CTC oracle, Landauer involution and spiral).

Each claim is recomputed from the definitions printed on the page, by exhaustive
enumeration with integers and fractions only.  Usage:
    python3 ch38-s65-num-audit.py              # normal run
    python3 ch38-s65-num-audit.py --mutate ID  # control: claim ID must turn DIFFERENT
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fractions import Fraction  # noqa: E402
from itertools import combinations, product  # noqa: E402

from ch38_s65_s68_num_audit_common import ACT, Audit, B8, DELTA8, f2_rank, popcount, split  # noqa: E402

A = Audit("38.65")


def bit(w, i):
    return (w >> i) & 1


def term_value(term, w):
    poles, corner = term
    return int(all(bit(w, p) == c for p, c in zip(poles, corner)))


def energy(terms):
    return [sum(term_value(t, w) for t in terms) for w in range(64)]


def neighbours(w):
    return [w ^ (1 << i) for i in range(6)]


def cool_step(E, w):
    """Page rule (line 17): flip one bit only if dE < 0; steepest descent,
    ties broken by the lowest pole index; otherwise stay frozen."""
    deltas = [E[w ^ (1 << i)] - E[w] for i in range(6)]
    m = min(deltas)
    if m >= 0:
        return w
    return w ^ (1 << deltas.index(m))


def cool(E, w, ticks):
    for _ in range(ticks):
        w = cool_step(E, w)
    return w


def descending(E, w):
    return [v for v in neighbours(w) if E[v] < E[w]]


def steepest(E, w):
    """Neighbours reached by a steepest-descent flip (all tie choices)."""
    deltas = [E[v] - E[w] for v in neighbours(w)]
    m = min(deltas)
    return [] if m >= 0 else [v for v, d in zip(neighbours(w), deltas) if d == m]


def terminals(E, moves=descending):
    """Local minima reachable by repeated moves.  moves = descending: any flip
    with dE < 0 is allowed (reading R2 of 'any strict-descent rule');
    moves = steepest: only steepest flips, ties broken arbitrarily (reading R1)."""
    order = sorted(range(64), key=lambda w: E[w])
    term = {}
    for w in order:
        down = moves(E, w)
        term[w] = frozenset([w]) if not down else frozenset().union(*(term[v] for v in down))
    return term


def terminals_by_iteration(E, moves=descending):
    """Second algorithm: fixed-point iteration over all states, no energy sort."""
    term = {w: (frozenset([w]) if not moves(E, w) else frozenset()) for w in range(64)}
    changed = True
    while changed:
        changed = False
        for w in range(64):
            down = moves(E, w)
            if down:
                new = frozenset().union(*(term[v] for v in down))
                if new != term[w]:
                    term[w], changed = new, True
    return term


# ---------------------------------------------------------------- Chair7 term
pairs = set()
for poles in combinations(range(6), 3):
    for corner in product((0, 1), repeat=3):
        ones = sum(term_value((poles, corner), w) for w in range(64))
        pairs.add((64 - ones, ones))
A.check("s65-01", "single Chair7 term on 3 distinct poles: (#zero, #one) over all 160 terms",
        [(56, 8)], sorted(pairs))

# ---------------------------------------------------------------- funnel
b42 = [bit(42, i) for i in range(6)]
funnel = []
for i in range(6):
    for u, v in product((0, 1), repeat=2):
        funnel.append(((i, (i + 1) % 6, (i + 2) % 6), (1 - b42[i], u, v)))
A.check("s65-02", "number of distinct funnel terms (6 poles x 4 neighbour states)",
        24, len(set(funnel)))
halves = True
for i in range(6):
    sets = [frozenset(w for w in range(64) if term_value(t, w)) for t in funnel[4 * i:4 * i + 4]]
    disjoint = all(not (s & t) for s, t in combinations(sets, 2))
    union = frozenset().union(*sets)
    halves = halves and disjoint and union == frozenset(w for w in range(64) if bit(w, i) != b42[i])
A.check("s65-03", "per pole the 4 funnel terms are disjoint and tile {w: b_i(w) != b_i(42)}",
        True, halves)
Ef = energy(funnel)
A.check("s65-04", "#w with E_funnel(w) = d_H(w, 42)", 64,
        sum(1 for w in range(64) if Ef[w] == popcount(w ^ 42)))
A.check("s65-05", "zero set of E_funnel", frozenset({42}),
        frozenset(w for w in range(64) if Ef[w] == 0))
A.check("s65-06", "E_funnel shell counts E = 0..6", [1, 6, 15, 20, 15, 6, 1],
        [sum(1 for w in range(64) if Ef[w] == e) for e in range(7)])
A.check("s65-07", "sum of E_funnel over 64 states, and 24 x 8", (192, 192), (sum(Ef), 24 * 8))
min_drop = {min(Ef[v] - Ef[w] for v in neighbours(w)) for w in range(64) if w != 42}
n_down_ok = all(len(descending(Ef, w)) == popcount(w ^ 42) for w in range(64))
traps = [w for w in range(64) if w != 42 and not descending(Ef, w)]
A.check("s65-08", "funnel: {min dE over flips, w != 42}; #downhill flips = d_H(w,42); #traps",
        ({-1}, True, 0), (frozenset(min_drop), n_down_ok, len(traps)))
ticks_needed = []
monotone = True
for w0 in range(64):
    w, t = w0, 0
    while w != 42 and t < 10:
        nxt = cool_step(Ef, w)
        monotone = monotone and Ef[nxt] < Ef[w]
        w, t = nxt, t + 1
    ticks_needed.append(t if w == 42 else None)
A.check("s65-09", "funnel cooling: #w with C^6(w) = 42; max ticks; strictly decreasing",
        (64, 6, True),
        (sum(1 for w in range(64) if cool(Ef, w, 6) == 42), max(ticks_needed), monotone))

# ---------------------------------------------------------------- glass
ALT = {(0, 1, 0), (1, 0, 1)}
windows = [(i, (i + 1) % 6, (i + 2) % 6) for i in range(6)]
glass = [(p, c) for p in windows for c in product((0, 1), repeat=3) if c not in ALT]
glass.append(((0, 2, 4), (1, 1, 1)))
Eg = energy(glass)
per_window_ok = all(
    sum(term_value(t, w) for t in glass[6 * i:6 * i + 6]) == int(tuple(bit(w, p) for p in windows[i]) not in ALT)
    for i in range(6) for w in range(64))
A.check("s65-10", "glass terms: (#window terms, #antipodal terms, total); window sum is 0 iff alternating",
        (36, 1, 37, True), (len(glass) - 1, 1, len(set(glass)), per_window_ok))


def d_bonds(w):
    return [bit(w, i) ^ bit(w, (i + 1) % 6) for i in range(6)]


def V_window_sum(w):
    d = d_bonds(w)
    return sum(1 for i in range(6) if not (d[i] and d[(i + 1) % 6]))


def V37(w):
    return int(bit(w, 0) and bit(w, 2) and bit(w, 4))


# second, independent formula: windows alternate iff both bonds are antiferromagnetic
Eg_alt = [V_window_sum(w) + V37(w) for w in range(64)]
A.info("s65-10b", "E_glass from terms equals the bond formula for all 64 states", Eg == Eg_alt)
A.check("s65-11", "E_glass(42) and the zero set", (0, frozenset({42})),
        (Eg[42], frozenset(w for w in range(64) if Eg[w] == 0)))
A.check("s65-12", "E_glass(21)", 1, Eg[21])
others = [w for w in range(64) if w not in (21, 42)]
A.check("s65-13", "min E_glass over the 62 other states; their Hamming distances to 21",
        (3, frozenset({1, 2, 3, 4, 5})),
        (min(Eg[w] for w in others), frozenset(popcount(w ^ 21) for w in others)))
low = [w for w in range(64) if w != 21 and Eg[w] <= Eg[21]]
A.check("s65-14", "barrier min E(others) - E(21); bits to flip from 21 to the only E<=1 state; 21 xor 63",
        (2, 6, 42), (min(Eg[w] for w in others) - Eg[21], min(popcount(w ^ 21) for w in low), 21 ^ 63))
A.check("s65-15", "E_glass(18) and the energies of its six neighbours",
        (4, frozenset({4, 5})), (Eg[18], frozenset(Eg[v] for v in neighbours(18))))
frozen6 = [w for w in range(64) if Eg[cool(Eg, w, 6)] > 0]
A.check("s65-16", "under the page rule, #w with E_glass(C^6(w)) > 0 is >= 19", True, len(frozen6) >= 19)
A.check("s65-16a", "exact number frozen at E > 0 after 6 ticks (page rule)", 35, len(frozen6))
A.info("s65-16b", "states frozen at E > 0 after 6 ticks (page rule)", frozenset(frozen6))
A.info("s65-16c", "C^6 = C^7 for all states (cooling finished within 6 ticks)",
       all(cool(Eg, w, 6) == cool(Eg, w, 7) for w in range(64)))
TERM = terminals(Eg)
TERM1 = terminals(Eg, steepest)
A.info("s65-16d", "terminal sets agree with a fixed-point iteration (readings R2 and R1)",
       TERM == terminals_by_iteration(Eg) and TERM1 == terminals_by_iteration(Eg, steepest))
for key, tag, T in (("R2", "R2 any dE<0 flip", TERM), ("R1", "R1 steepest flip, any tie rule", TERM1)):
    must_pos = [w for w in range(64) if all(Eg[m] > 0 for m in T[w])]
    can_pos = [w for w in range(64) if any(Eg[m] > 0 for m in T[w])]
    A.check(f"s65-16e-{key}", f"{tag}: least number, over all rules, of states ending at E > 0", 28, len(must_pos))
    A.info(f"s65-16e-{key}-max", f"{tag}: largest number, over all rules, of states ending at E > 0", len(can_pos))
A.info("s65-16f", "all local minima (no flip with dE < 0) and their energies",
       {w: Eg[w] for w in range(64) if not descending(Eg, w)})

# ---------------------------------------------------------------- bond variables
par = {sum(d_bonds(w)) % 2 for w in range(64)}
ks = {d_bonds(w).count(0) for w in range(64)}
A.check("s65-17", "xor of the six bonds is 0; possible k = #{d_i = 0}",
        (frozenset({0}), frozenset({0, 2, 4, 6})), (frozenset(par), frozenset(ks)))
A.check("s65-18", "E_glass spectrum E = 0..7", [1, 1, 0, 9, 21, 9, 22, 1],
        [sum(1 for w in range(64) if Eg[w] == e) for e in range(8)])
A.check("s65-19", "sum of E_glass, and 37 x 8", (296, 296), (sum(Eg), 37 * 8))


def k_of(w):
    return d_bonds(w).count(0)


def zero_bond_gap(w):
    z = [i for i, d in enumerate(d_bonds(w)) if d == 0]
    g = (z[1] - z[0]) % 6
    return min(g, 6 - g)


k0 = sorted(w for w in range(64) if k_of(w) == 0)
A.check("s65-20", "k = 0 row: states; window sums; V37 at 42 and 21",
        (frozenset({21, 42}), frozenset({0}), 0, 1),
        (frozenset(k0), frozenset(V_window_sum(w) for w in k0), V37(42), V37(21)))
adj = [w for w in range(64) if k_of(w) == 2 and zero_bond_gap(w) == 1]
A.check("s65-21", "k = 2 adjacent row: #states; equals N(42) u N(21); window sums; V37 values",
        (12, True, frozenset({3}), frozenset({0, 1})),
        (len(adj), frozenset(adj) == frozenset(neighbours(42) + neighbours(21)),
         frozenset(V_window_sum(w) for w in adj), frozenset(V37(w) for w in adj)))
A.check("s65-22", "neighbours of 42: energies; unique descending neighbour 42; cool to 42",
        (frozenset({3}), True, True),
        (frozenset(Eg[v] for v in neighbours(42)),
         all(descending(Eg, v) == [42] for v in neighbours(42)),
         all(cool(Eg, v, 6) == 42 for v in neighbours(42))))
n21 = neighbours(21)
A.check("s65-23", "neighbours of 21: E = 3 set; E = 4 set; each has 21 as unique descending neighbour",
        (frozenset({5, 17, 20}), frozenset({23, 29, 53}), True),
        (frozenset(v for v in n21 if Eg[v] == 3), frozenset(v for v in n21 if Eg[v] == 4),
         all(descending(Eg, v) == [21] for v in n21)))
sep = [w for w in range(64) if k_of(w) == 2 and zero_bond_gap(w) > 1]
A.check("s65-24", "k = 2 separated row: #states; #gap 2; #gap 3; window sums; V37; energies",
        (18, 12, 6, frozenset({4}), frozenset({0}), frozenset({4})),
        (len(sep), sum(1 for w in sep if zero_bond_gap(w) == 2), sum(1 for w in sep if zero_bond_gap(w) == 3),
         frozenset(V_window_sum(w) for w in sep), frozenset(V37(w) for w in sep), frozenset(Eg[w] for w in sep)))
dbl21 = frozenset(21 ^ (1 << i) ^ (1 << ((i + 1) % 6)) for i in range(6))
dd = [descending(Eg, w) for w in sorted(dbl21)]
A.check("s65-25", "adjacent double flips of 21; each has one descending neighbour, inside {5,17,20}",
        (frozenset({13, 19, 22, 25, 37, 52}), True),
        (dbl21, all(len(d) == 1 and d[0] in (5, 17, 20) for d in dd)))
anti = frozenset(w for w in sep if zero_bond_gap(w) == 3)
A.check("s65-26", "antipodal k = 2 states; all are strict local minima (no dE < 0 flip)",
        (frozenset({9, 18, 27, 36, 45, 54}), True), (anti, all(not descending(Eg, w) for w in anti)))
high = [w for w in range(64) if k_of(w) >= 4]
four = [w for w in high if k_of(w) == 4]
A.check("s65-27", "k >= 4: #states; #four-wall; six-wall set; four-wall window sums; four-wall E; E(0); E(63)",
        (32, 30, frozenset({0, 63}), frozenset({5, 6}), frozenset({5, 6}), 6, 7),
        (len(high), len(four), frozenset(w for w in high if k_of(w) == 6),
         frozenset(V_window_sum(w) for w in four), frozenset(Eg[w] for w in four), Eg[0], Eg[63]))
tick_set = set()
for w0 in high:
    w, t = w0, 0
    while k_of(w) >= 4 and t < 10:
        w, t = cool_step(Eg, w), t + 1
    tick_set.add(t if k_of(w) <= 2 else None)
A.check("s65-28", "k >= 4 states: all non-minimal; ticks (page rule) to reach the k <= 2 shells",
        (True, frozenset({1, 2})), (all(descending(Eg, w) for w in high), frozenset(tick_set)))
must21 = frozenset(w for w in range(64) if TERM[w] == frozenset({21}))
must21_r1 = frozenset(w for w in range(64) if TERM1[w] == frozenset({21}))
listed13 = frozenset({21}) | frozenset(n21) | dbl21
A.check("s65-29", "k <= 2 states that end in 21 under every rule, readings R2 and R1 (13 listed states)",
        (listed13, listed13),
        (frozenset(w for w in must21 if k_of(w) <= 2), frozenset(w for w in must21_r1 if k_of(w) <= 2)))
A.info("s65-29a", "all states (any k) that end in 21 under every rule, reading R2", must21)
A.info("s65-29b", "all states (any k) that end in 21 under every rule, reading R1", must21_r1)
A.info("s65-29c", "energies, k and descending neighbours of the extra states",
       {w: (Eg[w], k_of(w), tuple(descending(Eg, w))) for w in sorted(must21 - listed13)})
A.check("s65-30", "#weak minima frozen under every rule; lower bound 13 + 6 on frozen states",
        (6, 19), (len(anti), len(listed13) + len(anti)))
ring = [18, 22, 54, 52, 36, 37, 45, 13, 9, 25, 27, 19, 18]
ring_ok = all(popcount(a ^ b) == 1 for a, b in zip(ring, ring[1:])) and all(Eg[w] == 4 for w in ring)
A.check("s65-31", "ring 18->22->...->19->18: single flips, all E = 4, #distinct; 22->20 flip to E = 3",
        (True, 12, True), (ring_ok, len(set(ring)), popcount(22 ^ 20) == 1 and Eg[20] == 3))
level4 = {w for w in range(64) if Eg[w] == 4}
comp, stack = {18}, [18]
while stack:
    w = stack.pop()
    for v in neighbours(w):
        if v in level4 and v not in comp:
            comp.add(v)
            stack.append(v)
A.info("s65-31a", "size of the connected component of the E = 4 level set that contains the ring", len(comp))

# ---------------------------------------------------------------- H^1 of the triangle complex
tris = [frozenset(t) for t in windows] + [frozenset((0, 2, 4))]
edges = sorted({frozenset(e) for t in tris for e in combinations(sorted(t), 2)}, key=sorted)
eidx = {e: i for i, e in enumerate(edges)}
d1_rows = [sum(1 << v for v in e) for e in edges]                    # edges -> vertices
d2_rows = [sum(1 << eidx[frozenset(e)] for e in combinations(sorted(t), 2)) for t in tris]
h1_dim = (len(edges) - f2_rank(d1_rows)) - f2_rank(d2_rows)
# second reading: Cech nerve of the cover by the 7 triples
nerve_v = list(range(len(tris)))
nerve_e = [frozenset(p) for p in combinations(nerve_v, 2) if tris[p[0]] & tris[p[1]]]
nerve_t = [frozenset(q) for q in combinations(nerve_v, 3) if tris[q[0]] & tris[q[1]] & tris[q[2]]]
neidx = {e: i for i, e in enumerate(nerve_e)}
n1 = [sum(1 << v for v in e) for e in nerve_e]
n2 = [sum(1 << neidx[frozenset(e)] for e in combinations(sorted(t), 2)) for t in nerve_t]
nerve_h1 = (len(nerve_e) - f2_rank(n1)) - f2_rank(n2)
A.check("s65-32", "dim H^1 over F2: complex of the 7 triples; Cech nerve of the 7 triples", (0, 0),
        (h1_dim, nerve_h1))

# ---------------------------------------------------------------- L2 dilution and horizon
w_l2 = [Fraction(1, 64 ** K) for K in range(1, 5)]
amp_ok = all((Fraction(1, 8 ** K)) ** 2 == w_l2[K - 1] and 64 ** K * w_l2[K - 1] == 1 for K in range(1, 5))
A.check("s65-33", "W_L2(K) = 64^-K, K = 1..4; (8^-K)^2 = W and 64^K branches sum to 1",
        ([Fraction(1, 64), Fraction(1, 4096), Fraction(1, 262144), Fraction(1, 16777216)], True),
        (w_l2, amp_ok))
A.check("s65-34", "dtau_P(K) = floor(4096 / 64), K = 1..4", [64, 64, 64, 64], [4096 // 64 for _ in range(4)])
A.check("s65-35", "dtau_NP(K) = floor(4096 / 64^K), K = 1..4; loads at K = 2, 3, 4",
        ([64, 1, 0, 0], (4096, 262144, 16777216)),
        ([4096 // 64 ** K for K in range(1, 5)], (64 ** 2, 64 ** 3, 64 ** 4)))

# ---------------------------------------------------------------- CTC oracle


def f_ctc(w):
    return 42 if w == 42 else (w + 1) % 64


image = frozenset(f_ctc(w) for w in range(64))
A.check("s65-36", "f_CTC: fixed points; f(41); f(42); |image|; states without preimage",
        (frozenset({42}), 42, 42, 63, frozenset({43})),
        (frozenset(w for w in range(64) if f_ctc(w) == w), f_ctc(41), f_ctc(42), len(image),
         frozenset(range(64)) - image))
A.info("s65-37", "a bijection fixing 42 maps no other state to 42 (injectivity) - derivation item",
       "not enumerated")

# ---------------------------------------------------------------- Landauer involution


def phi_cool(z):
    w, r = z >> 6, z & 63
    return 64 * (r ^ 42) + (w ^ 42)


A.check("s65-38", "Phi_cool: #z with Phi(Phi(z)) = z; |image|", (4096, 4096),
        (sum(1 for z in range(4096) if phi_cool(phi_cool(z)) == z), len({phi_cool(z) for z in range(4096)})))
cold = [phi_cool(64 * w) for w in range(64)]
A.check("s65-39", "cold inputs (w,0): #mapped to (42, w xor 42); #distinct radiation states; wt = E_funnel",
        (64, 64, 64),
        (sum(1 for w in range(64) if cold[w] == 64 * 42 + (w ^ 42)), len({c & 63 for c in cold}),
         sum(1 for w in range(64) if popcount(w ^ 42) == Ef[w])))
A.check("s65-40", "#(w, r) with r != 0 whose image has system part 42", 0,
        sum(1 for z in range(4096) if (z & 63) != 0 and (phi_cool(z) >> 6) == 42))

# ---------------------------------------------------------------- Landauer spiral


def sigma(z):
    w, r = z >> 6, z & 63
    return 64 * ((w + 1) % 64) + (r + 1) % 64


seen, sizes = set(), []
for z0 in range(4096):
    if z0 in seen:
        continue
    z, n = z0, 0
    while True:
        seen.add(z)
        z, n = sigma(z), n + 1
        if z == z0:
            break
    sizes.append(n)
z = 0
for _ in range(64):
    z = sigma(z)
A.check("s65-41", "Sigma_spiral: |image|; #orbits; orbit sizes; Sigma^64(0,0)",
        (4096, 64, frozenset({64}), 0),
        (len({sigma(z) for z in range(4096)}), len(sizes), frozenset(sizes), z))
orbit0 = []
z = 0
for _ in range(64):
    z = sigma(z)
    orbit0.append(z)
A.check("s65-42", "Sigma^42(0,0) as (w, r) and as z; hex; z of (42, 0); (42,0) on the orbit of (0,0)",
        ((42, 42), 2730, "0xaaa", 2688, False),
        (split(orbit0[41]), orbit0[41], hex(orbit0[41]), 64 * 42, 64 * 42 in orbit0))
fac, n, p = [], 2730, 2
while n > 1:
    while n % p == 0:
        fac.append(p)
        n //= p
    p += 1
A.check("s65-43", "prime factorisation of 2730", [2, 3, 5, 7, 13], fac)
A.check("s65-44", "Delta8 share of Omega64; B8 share of 4096; #constant words onto Delta8 points",
        (Fraction(1, 8), Fraction(1, 512), 8),
        (Fraction(len(DELTA8), 64), Fraction(len(B8), 4096),
         sum(1 for h in range(4096) if len(set(ACT[h])) == 1 and ACT[h][0] in DELTA8)))
A.skip("s65-45", "Omega(8^K) query lower bound; Farhi 2001 and Altshuler-Krovi-Roland 2010 results",
       "literature asymptotics, outside finite recomputation")
A.check("s65-46", "6-bit binary forms of 42, 21, 18", ("101010", "010101", "010010"),
        (format(42, "06b"), format(21, "06b"), format(18, "06b")))

A.finish()
