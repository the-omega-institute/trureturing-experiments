"""Independent exact recomputation of the finite claims of Section 38.60.

Integers and fractions only; exhaustive enumeration wherever the claim is finite.
Run: python3 ch38-s60-num-audit.py [--control]
Exit code 2 when a recomputed value differs from the page value.
"""
import os
import sys
from fractions import Fraction
from itertools import combinations
from math import comb, gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ch38_s60_s64_num_audit_common as C  # noqa: E402

F = Fraction


def octant_boundaries():
    """Boundary chains of the 8 octant triangles on the 12-arc basis."""
    arcs = [(0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (0, 5),
            (1, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5)]
    idx = {a: k for k, a in enumerate(arcs)}
    bd = {}
    for sx in (+1, -1):
        for sy in (+1, -1):
            for sz in (+1, -1):
                ix = 0 if sx > 0 else 1
                iy = 2 if sy > 0 else 3
                iz = 4 if sz > 0 else 5
                h = sx * sy * sz
                v = [0] * 12
                v[idx[(ix, iy)]] += h
                v[idx[(iy, iz)]] += h
                v[idx[(ix, iz)]] -= h
                bd[(sx, sy, sz)] = v
    return arcs, bd


def main(control):
    A = C.Audit("Section 38.60 finite claims", control)

    # C01 great circle: +X -> +Y -> -X -> -Y is 3 quarter arcs forward, 1 backward
    circle = ["+X", "+Y", "-X", "-Y"]
    fwd_arcs = circle.index("-Y") - circle.index("+X")
    bwd_arcs = len(circle) - fwd_arcs
    A.check("38.60-C01 270/360 = 3/4 = 1 - 90/360 (3 arcs vs 1 arc)",
            (F(3, 4), F(3, 4), 3, 1),
            (F(3 * 90, 4 * 90), 1 - F(90, 360), fwd_arcs, bwd_arcs))
    A.check("38.60-C01b complement of (0,1/4) in (0,1) has mass 1 - 1/4", F(3, 4), 1 - F(1, 4))

    # C02/C03 P(E_d): shell sum = inclusion-exclusion = 1 - 2^-d, d = 1..12, by enumeration
    ok_identity, ok_halfspaces = True, True
    for d in range(1, 13):
        states = range(2 ** d)
        full = 2 ** d - 1
        E = [s for s in states if s != full]
        H = [frozenset(s for s in states if not (s >> k) & 1) for k in range(d)]
        union = frozenset().union(*H)
        shells = sum(F(comb(d, j), 2 ** d) for j in range(1, d + 1))
        ie = sum((-1) ** (r - 1) * comb(d, r) * F(1, 2 ** r) for r in range(1, d + 1))
        # literal inclusion-exclusion over the 2^d - 1 nonempty index sets for d <= 12
        ie_lit = F(0)
        nterms = 0
        for r in range(1, d + 1):
            for J in combinations(range(d), r):
                inter = frozenset(states)
                for k in J:
                    inter &= H[k]
                ie_lit += (-1) ** (r - 1) * F(len(inter), 2 ** d)
                nterms += 1
        target = 1 - F(1, 2 ** d)
        ok_identity &= (shells == ie == ie_lit == target == F(len(E), 2 ** d)) and nterms == 2 ** d - 1
        ok_halfspaces &= all(len(h) == 2 ** (d - 1) for h in H) and union == frozenset(E)
        if d == 3:
            d3 = (F(3 + 3 + 1, 8), ie_lit, F(12 - 6 + 1, 8), 1 - F(1, 8), nterms)
        if d == 6:
            d6 = (target, nterms)
        if d == 12:
            d12 = (target, nterms)
    A.check("38.60-C02 shell sum = inclusion-exclusion = 1 - 2^-d for d = 1..12", True, ok_identity)
    A.check("38.60-C03 |H_k| = 2^(d-1) and E_d = union of H_k for d = 1..12", True, ok_halfspaces)
    A.check("38.60-C04 d=3: (3+3+1)/8 = IE = (12-6+1)/8 = 1-1/8 = 7/8, 7 terms",
            (F(7, 8), F(7, 8), F(7, 8), F(7, 8), 7), d3)
    A.check("38.60-C05 d=6: 63/64 with 63 terms", (F(63, 64), 63), d6)
    A.check("38.60-C06 d=12: 4095/4096 with 4095 terms", (F(4095, 4096), 4095), d12)

    # C07-C09 integral 1-chains on the 6-12-8 skeleton
    arcs, bd = octant_boundaries()
    total = [sum(v[k] for v in bd.values()) for k in range(12)]
    pair_ok = 0
    for k in range(12):
        users = [(o, v[k]) for o, v in bd.items() if v[k] != 0]
        opp = len(users) == 2 and users[0][1] == -users[1][1]
        chir = len(users) == 2 and (users[0][0][0] * users[0][0][1] * users[0][0][2]
                                    == -(users[1][0][0] * users[1][0][1] * users[1][0][2]))
        pair_ok += 1 if (opp and chir) else 0
    A.check("38.60-C07 sum of the 8 octant boundaries is the zero vector",
            [0] * 12, total)
    A.check("38.60-C07b arcs shared by two octants of opposite chirality (of 12)", 12, pair_ok)
    chair = [o for o in bd if o != (1, 1, 1)]
    s7 = [sum(bd[o][k] for o in chair) for k in range(12)]
    minus_d = [-x for x in bd[(1, 1, 1)]]
    A.check("38.60-C08 sum over Chair7 octants = -boundary(+,+,+) = [-1,0,0,0,1,0,0,0,-1,0,0,0]",
            ([-1, 0, 0, 0, 1, 0, 0, 0, -1, 0, 0, 0], True), (s7, s7 == minus_d))
    incid = sum(1 for o in chair for k in range(12) if bd[o][k] != 0)
    interior = [k for k in range(12) if sum(1 for o in chair if bd[o][k] != 0) == 2]
    cancelled = sum(1 for k in interior
                    if sum(bd[o][k] for o in chair) == 0) * 2
    surviving = [k for k in range(12) if sum(1 for o in chair if bd[o][k] != 0) == 1]
    A.check("38.60-C09a Chair7 forward route: 7 x 3 nonzero oriented incidences", 21, incid)
    A.check("38.60-C09b interior wall arcs (each a cancelling pair) and incidences removed",
            (9, 18), (len(interior), cancelled))
    A.check("38.60-C09c surviving incidences 21 - 18 and their arcs {e0, e4, e8}",
            (3, frozenset({0, 4, 8})), (incid - cancelled, frozenset(surviving)))
    proj = [[1 if (i == j and i in (0, 4, 8)) else 0 for j in range(12)] for i in range(12)]
    rk = C.q_rank(proj)
    kernel_basis_is_interior = sorted(set(range(12)) - {0, 4, 8}) == sorted(interior)
    A.check("38.60-C09d collar projection: rank 3, nullity 9, 12 = 9 + 3, kernel spanned by interior arcs",
            (3, 9, True), (rk, 12 - rk, kernel_basis_is_interior))
    back = sum(1 for x in minus_d if x != 0)
    A.check("38.60-C09e backward route: 3 collar incidences, 0 cancellations", (3, 0), (back, 0))

    # C10-C14 modulus 2730
    primes = [2, 3, 5, 7, 13]
    prod = 1
    for p in primes:
        prod *= p
    A.check("38.60-C10 2730 = 0xAAA = 2*3*5*7*13", (2730, 2730), (0xAAA, prod))
    levels, counts = [], []
    for r in range(1, 6):
        s = 0
        for J in combinations(primes, r):
            q = 1
            for p in J:
                q *= p
            assert 2730 % q == 0
            s += 2730 // q
        levels.append(s)
        counts.append(comb(5, r))
    ie = sum((-1) ** r * s for r, s in enumerate(levels))
    direct = sum(1 for n in range(2730) if any(n % p == 0 for p in primes))
    A.check("38.60-C11 level sums 3421-1560+322-30+1 = 2154 = direct count, terms 5+10+10+5+1 = 31",
            ([3421, 1560, 322, 30, 1], 2154, 2154, [5, 10, 10, 5, 1], 31),
            (levels, ie, direct, counts, sum(counts)))
    phi_direct = sum(1 for n in range(2730) if gcd(n, 2730) == 1)
    phi_prod = 1
    for p in primes:
        phi_prod *= p - 1
    A.check("38.60-C12 phi(2730) = 1*2*4*6*12 = 576 and 2730 - 576 = 2154",
            (576, 576, 2154), (phi_direct, phi_prod, 2730 - phi_direct))
    A.check("38.60-C13 2154/2730 reduces to 359/455", F(359, 455), F(direct, 2730))
    rank1 = sum(1 for H in range(4096) if C.rank(H) == 1)
    A.check("38.60-C14 rank-1 layer of M4096 has 9 x 64 = 576 elements", 576, rank1)

    # C15 64-bit register masks
    serial = 0
    ticks = 0
    for w in range(64):
        if w != 42:
            serial |= 1 << w
            ticks += 1
    full = 2 ** 64 - 1
    spatial = full ^ (1 << 42)
    zero_bits = [k for k in range(64) if not (spatial >> k) & 1]
    A.check("38.60-C15 full mask, bit 42, XOR result, weights, 63 serial ticks, only bit 42 cleared",
            ("0xFFFFFFFFFFFFFFFF", 64, "0x0000040000000000", "0xFFFFFBFFFFFFFFFF", 63, 63, True, [42]),
            (C.hex64(full), C.popcount(full), C.hex64(1 << 42), C.hex64(spatial),
             C.popcount(spatial), ticks, serial == spatial, zero_bits))

    # C16 every 3-literal clause on 3 distinct bits of the 6-bit cube
    ok = True
    n_clauses = 0
    for vars_ in combinations(range(6), 3):
        for signs in range(8):
            lits = [(v, (signs >> t) & 1) for t, v in enumerate(vars_)]  # literal true iff bit == sign
            Hs = [frozenset(w for w in range(64) if C.bit(w, v) == s) for v, s in lits]
            S = Hs[0] | Hs[1] | Hs[2]
            Fc = frozenset(range(64)) - S
            ie3 = (sum(len(h) for h in Hs) - sum(len(a & b) for a, b in combinations(Hs, 2))
                   + len(Hs[0] & Hs[1] & Hs[2]))
            ok &= (len(S) == 56 == ie3 and [len(h) for h in Hs] == [32] * 3
                   and all(len(a & b) == 16 for a, b in combinations(Hs, 2))
                   and len(Hs[0] & Hs[1] & Hs[2]) == 8 and len(Fc) == 8)
            n_clauses += 1
    A.check("38.60-C16 all 160 clauses: |S| = 96-48+8 = 64-8 = 56 (7/8), |H| = 32, |F| = 8",
            (160, True, F(56, 64)), (n_clauses, ok, F(56, 64)))

    # C17-C22 the three Chair7 regimes
    c_low = C.avoid((0, 1, 2), [(1, 1, 1)])
    c_high = C.avoid((3, 4, 5), [(1, 1, 1)])
    inter = c_low & c_high
    A.check("38.60-C17 regime (i): |S_low & S_high| = 49, 49/64 = (7/8)^2, 49*64 = 56*56 = 3136",
            (49, F(49, 64), 3136, 3136),
            (len(inter), F(7, 8) * F(7, 8), len(inter) * 64, len(c_low) * len(c_high)))
    corners = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    eight = [C.avoid((0, 1, 2), [k]) for k in corners]
    forbidden = [frozenset(range(64)) - s for s in eight]
    partition = (all(len(f) == 8 for f in forbidden)
                 and all(not (a & b) for a, b in combinations(forbidden, 2))
                 and frozenset().union(*forbidden) == frozenset(range(64)))
    naive = F(7, 8) ** 8
    A.check("38.60-C18 regime (ii): each 56/64, (7/8)^8 = 5764801/16777216 ~ 0.3436, meet 0/64, partition",
            (True, F(5764801, 16777216), "0.3436", 0, True),
            (all(len(s) == 56 for s in eight), naive, C.round_half_up(naive, 4),
             len(frozenset(range(64)).intersection(*eight)), partition))
    A.check("38.60-C19 treewidth of the single-triad primal graph", 2,
            C.treewidth(range(6), [(0, 1), (1, 2), (0, 2)]))
    lo = (0, 1, 0)
    hi = (1, 0, 1)
    lo_val = lo[0] + 2 * lo[1] + 4 * lo[2]
    hi_val = hi[0] + 2 * hi[1] + 4 * hi[2]
    A.check("38.60-C20 (0,1,0) <-> 2, (1,0,1) <-> 5, 2 + 8*5 = 42", (2, 5, 42),
            (lo_val, hi_val, lo_val + 8 * hi_val))
    clauses = ([((0, 1, 2), k) for k in corners if k != lo]
               + [((3, 4, 5), k) for k in corners if k != hi])
    sets = [C.avoid(v, [k]) for v, k in clauses]
    meet = frozenset(range(64)).intersection(*sets)
    A.check("38.60-C21 regime (iii): 14 clauses leave {42}, mask 2^42, 1/64 = (1/8)(1/8)",
            (14, frozenset({42}), "0x0000040000000000", F(1, 64)),
            (len(clauses), meet, C.hex64(C.mask_of(meet)), F(len(meet), 64)))
    passes = lambda w: sum(1 for s in sets if w in s)
    low21 = C.pattern(21, (0, 1, 2))
    high21 = C.pattern(21, (3, 4, 5))
    A.check("38.60-C22 w=42 passes 14/14; w=21 (low 5, high 2) passes 12/14, one miss per triad",
            (14, 12, 5, 2, 1, 1),
            (passes(42), passes(21), low21[0] + 2 * low21[1] + 4 * low21[2],
             high21[0] + 2 * high21[1] + 4 * high21[2],
             sum(1 for s in sets[:7] if 21 not in s), sum(1 for s in sets[7:] if 21 not in s)))
    return A.report()


if __name__ == "__main__":
    C.selftest_f4()
    C.run(main)
