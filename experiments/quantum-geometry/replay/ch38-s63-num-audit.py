"""Independent exact recomputation of the finite claims of Section 38.63.

Integers and fractions only; exhaustive enumeration wherever the claim is finite.
Run: python3 ch38-s63-num-audit.py [--control]
Exit code 2 when a recomputed value differs from the page value.
"""
import os
import sys
from fractions import Fraction
from itertools import combinations, product
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ch38_s60_s64_num_audit_common as C  # noqa: E402

F = Fraction
N = 6  # bits of the single cell


def cyl(k, r, n=N):
    return frozenset(w for w in range(2 ** n) if w % (2 ** k) == r)


def cond(E, k, r, n=N):
    S = cyl(k, r, n)
    return F(len(S & E), len(S))


def self_reduce(E, n=N):
    """Positivity-oracle self-reduction testing the bit-(k-1) = 1 branch first.

    Returns (queries, candidates, answers, remainders, conditional probabilities, result)."""
    E = frozenset(E)
    queries = 1
    if cond(E, 0, 0, n) == 0:
        return queries, [], [], [0], [F(0)], None
    r = 0
    cands, answers, rems, probs = [], [], [0], [cond(E, 0, 0, n)]
    for k in range(1, n + 1):
        cand = r + 2 ** (k - 1)
        queries += 1
        positive = cond(E, k, cand, n) > 0
        cands.append(cand)
        answers.append(positive)
        r = cand if positive else r
        rems.append(r)
        probs.append(cond(E, k, r, n))
    return queries, cands, answers, rems, probs, r


def clause_sat(w, vars_, forbidden):
    return C.pattern(w, vars_) != forbidden


def main(control):
    A = C.Audit("Section 38.63 finite claims", control)

    # C01 needle measure
    meas = []
    for K in (1, 2, 3):
        n = 6 * K
        size = 2 ** n
        single = sum(1 for w in range(size) if w == 42)
        meas.append((F(0, size), F(single, size)))
    A.check("38.63-C01 UNSAT measure 0 and single-witness measure 1/64, 1/4096, 1/262144 (K = 1, 2, 3)",
            [(F(0), F(1, 64)), (F(0), F(1, 4096)), (F(0), F(1, 262144))], meas)
    A.check("38.63-C01b 64^-K = 2^-6K for K = 1..10", True,
            all(F(1, 64 ** K) == F(1, 2 ** (6 * K)) for K in range(1, 11)))

    # C02 Bernoulli bound and total variation
    bern = all((1 - F(1, 2 ** n)) ** M >= 1 - M * F(1, 2 ** n) for n in range(1, 19) for M in range(1, 65))
    A.check("38.63-C02 (1 - 2^-n)^M >= 1 - M 2^-n for n = 1..18, M = 1..64", True, bern)
    tv_ok = True
    for n in range(1, 7):
        q = F(1, 2 ** n)
        for M in range(1, 11):
            tv = F(0)
            for v in product((0, 1), repeat=M):
                p0 = F(1) if not any(v) else F(0)
                p1 = F(1)
                for bit in v:
                    p1 *= q if bit else 1 - q
                tv += abs(p0 - p1)
            tv /= 2
            tv_ok &= tv == 1 - (1 - q) ** M and tv <= M * q
    joint_ok = True
    for n in (1, 2):
        for M in (1, 2, 3):
            size = 2 ** n
            tv = F(0)
            for ws in product(range(size), repeat=M):
                pw = F(1, size ** M)
                hits = tuple(1 if w == 0 else 0 for w in ws)  # witness w* = 0
                # law of (samples, verifier outputs): E empty gives outputs 0
                p0 = pw if not any(hits) else F(0)
                tv += (pw - p0) if any(hits) else 0
            joint_ok &= tv == 1 - (1 - F(1, size)) ** M
    A.check("38.63-C03 total variation of the M-sample law is 1 - (1 - 2^-n)^M <= M 2^-n (n <= 6, M <= 10)",
            (True, True), (tv_ok, joint_ok))

    # C04 the 8-point stride poll
    S8 = [(9 * k + 3) % 64 for k in range(8)]
    A.check("38.63-C04 S8 = [3,12,21,30,39,48,57,2], gcd(9,64) = 1, k = 2 gives 21, 42 missed",
            ([3, 12, 21, 30, 39, 48, 57, 2], 1, 21, False), (S8, gcd(9, 64), S8[2], 42 in S8))
    A.check("38.63-C05 empirical hit rates on UNSAT and on {42}: 0/8 and 0/8",
            (F(0, 8), F(0, 8)), (F(sum(1 for s in S8 if s in set()), 8), F(sum(1 for s in S8 if s == 42), 8)))

    # C06 dyadic cylinders and the total probability identity
    sizes_ok = all(len(cyl(k, r)) == 2 ** (N - k) for k in range(N + 1) for r in range(2 ** k))
    A.check("38.63-C06 |F_k(r)| = 2^(n-k) for n = 6, all k, r; F_0(0) = Omega64", (True, 64),
            (sizes_ok, len(cyl(0, 0))))
    tp_ok = all(cond({e}, k - 1, r) == F(1, 2) * cond({e}, k, r + 2 ** (k - 1)) + F(1, 2) * cond({e}, k, r)
                for e in range(64) for k in range(1, N + 1) for r in range(2 ** (k - 1)))
    A.check("38.63-C07 total probability identity for every singleton (hence every E by linearity)",
            True, tp_ok)
    law_ok = all(cond({w}, k, w % 2 ** k) == F(1, 2 ** (N - k)) == 2 ** k * F(1, 64)
                 for w in range(64) for k in range(N + 1))
    A.check("38.63-C08 P({w*} given F_k(r_k)) = 1/2^(n-k) = 2^k P({w*}) for all w*, k", True, law_ok)

    # C09 self-reduction runs
    q42 = self_reduce({42})
    A.check("38.63-C09 E = {42}: 7 queries, candidates (1,2,6,10,26,42), answers (F,T,F,T,F,T)",
            (7, [1, 2, 6, 10, 26, 42], [False, True, False, True, False, True]),
            (q42[0], q42[1], q42[2]))
    A.check("38.63-C10 E = {42}: remainders (0,0,2,2,10,10,42), probabilities 1/64 .. 1/1, result 42",
            ([0, 0, 2, 2, 10, 10, 42], [F(1, 64), F(1, 32), F(1, 16), F(1, 8), F(1, 4), F(1, 2), F(1)], 42),
            (q42[3], q42[4], q42[5]))
    q0 = self_reduce(set())
    A.check("38.63-C11 E = empty: one root query, probability 0/64, returns nothing",
            (1, F(0), None), (q0[0], q0[4][0], q0[5]))
    q2 = self_reduce({21, 42})
    A.check("38.63-C12 E = {21,42}: root 2/64 = 1/32, F_1(1) gives 1/32, chain (0,1,1,5,5,21,21), result 21",
            (F(1, 32), F(1, 32), [0, 1, 1, 5, 5, 21, 21],
             [F(1, 32), F(1, 32), F(1, 16), F(1, 8), F(1, 4), F(1, 2), F(1)], 21),
            (q2[4][0], cond({21, 42}, 1, 1), q2[3], q2[4], q2[5]))
    general_ok = True
    families = [frozenset({e}) for e in range(64)] + [frozenset(p) for p in combinations(range(64), 2)]
    families += [frozenset(s) for s in (range(0, 64, 3), range(5, 64, 7), range(32, 64), range(64))]
    for E in families:
        qn, _, _, _, probs, res = self_reduce(E)
        general_ok &= qn <= 1 + N and res in E and probs[-1] == 1
    A.check("38.63-C13 at most 1 + n = 7 queries and a witness of E for all singletons, all pairs and sample sets",
            True, general_ok)

    # C14 parity triangles on {0,1}^3 and their lift to Omega64
    cube = list(product((0, 1), repeat=3))
    pairs = [(0, 1), (1, 2), (0, 2)]

    def moments(target):
        sat = [[x for x in cube if (x[i] ^ x[j]) == target] for i, j in pairs]
        p1 = [F(len(s), 8) for s in sat]
        p2 = [F(len([x for x in cube if (x[pairs[a][0]] ^ x[pairs[a][1]]) == target
                     and (x[pairs[b][0]] ^ x[pairs[b][1]]) == target]), 8)
              for a, b in combinations(range(3), 2)]
        allsat = [x for x in cube if all((x[i] ^ x[j]) == target for i, j in pairs)]
        return p1, p2, F(len(allsat), 8), allsat

    s1, s2, s3, ssol = moments(0)
    u1, u2, u3, usol = moments(1)
    A.check("38.63-C14 S_SAT: P1 = [1/2]*3, P2 = [1/4]*3, P3 = 2/8 = 1/4, solutions {(0,0,0),(1,1,1)}",
            ([F(1, 2)] * 3, [F(1, 4)] * 3, F(1, 4), [(0, 0, 0), (1, 1, 1)]), (s1, s2, s3, ssol))
    A.check("38.63-C15 S_UNSAT: P1 = [1/2]*3, P2 = [1/4]*3, P3 = 0/8 = 0", ([F(1, 2)] * 3, [F(1, 4)] * 3, F(0)),
            (u1, u2, u3))
    A.check("38.63-C15b pairwise independence 1/4 = 1/2 x 1/2 in both systems", True,
            all(p == F(1, 2) * F(1, 2) for p in s2 + u2))
    fsat = [b for b in cube if b[0] != b[1] and b[1] != b[2] and b[2] == b[0]]
    flip = sorted((x[0], 1 ^ x[1], x[2]) for x in ssol)
    A.check("38.63-C16 F_SAT = {b0 != b1, b1 != b2, b2 = b0} has solutions {(0,1,0),(1,0,1)} = flip of S_SAT",
            ([(0, 1, 0), (1, 0, 1)], True), (fsat, flip == fsat))
    lift = lambda sols: sum(1 for w in range(64) if (C.bit(w, 0), C.bit(w, 1), C.bit(w, 2)) in sols)
    low = lambda w: (C.bit(w, 0), C.bit(w, 1), C.bit(w, 2))
    one_clause = {t: sum(1 for w in range(64) if (low(w)[0] ^ low(w)[1]) == t) for t in (0, 1)}
    two_clause = {t: sum(1 for w in range(64) if (low(w)[0] ^ low(w)[1]) == t and (low(w)[1] ^ low(w)[2]) == t)
                  for t in (0, 1)}
    A.check("38.63-C17 lift to Omega64 multiplies counts by 8: 32/64, 16/64 (both systems), 16/64 vs 0/64; |W| = 16 vs 2",
            ((F(32, 64), F(32, 64)), (F(16, 64), F(16, 64)), F(16, 64), F(0, 64), 16, 2),
            ((F(one_clause[0], 64), F(one_clause[1], 64)), (F(two_clause[0], 64), F(two_clause[1], 64)),
             F(lift(set(ssol)), 64), F(lift(set(usol)), 64), lift(set(ssol)), len(ssol)))
    A.check("38.63-C17b witness counts |W| for {21,42} and {42}", (2, 1), (len({21, 42}), len({42})))

    # C18 Sherali-Adams level 2 on S_UNSAT
    mu = {ij: {(0, 1): F(1, 2), (1, 0): F(1, 2), (0, 0): F(0), (1, 1): F(0)} for ij in pairs}
    singles = {}
    consistent = True
    for (i, j), dist in mu.items():
        for var, pos in ((i, 0), (j, 1)):
            marg = (sum(p for x, p in dist.items() if x[pos] == 0), sum(p for x, p in dist.items() if x[pos] == 1))
            if var in singles:
                consistent &= singles[var] == marg
            singles[var] = marg
    sat_weight = [sum(p for x, p in mu[ij].items() if x[0] ^ x[1] == 1) for ij in pairs]
    global_support = [x for x in cube if all((x[i] ^ x[j]) == 1 for i, j in pairs)]
    E_ss = {ij: sum(p * (-1) ** (x[0] + x[1]) for x, p in mu[ij].items()) for ij in pairs}
    pseudo = 3 + 2 * sum(E_ss.values())
    A.check("38.63-C18 SA2: marginals 1/2 consistent, each parity edge has weight 1, no global distribution",
            (True, {0: (F(1, 2), F(1, 2)), 1: (F(1, 2), F(1, 2)), 2: (F(1, 2), F(1, 2))}, [F(1)] * 3, 0),
            (consistent, singles, sat_weight, len(global_support)))
    A.check("38.63-C19 SA2 pseudo-expectation E[(s0+s1+s2)^2] = 3 - 6 = -3 < 0", (F(-3), True),
            (F(pseudo), pseudo < 0))
    moment = [[1, 0, 0, 0], [0, 1, -1, -1], [0, -1, 1, -1], [0, -1, -1, 1]]
    v = [0, 1, 1, 1]
    quad = sum(v[i] * moment[i][j] * v[j] for i in range(4) for j in range(4))
    A.check("38.63-C19b degree-2 moment matrix fails PSD at (0,1,1,1)", -3, quad)

    # C20 Chair7 clauses and the expectation law
    every_clause = all(sum(1 for w in range(64) if clause_sat(w, vs, k)) == 56
                       for vs in combinations(range(6), 3) for k in product((0, 1), repeat=3))
    A.check("38.63-C20 every canonical clause keeps 56/64 = 7/8 and kills 8 states", (True, F(7, 8)),
            (every_clause, F(56, 64)))
    unsat8 = [((0, 1, 2), k) for k in product((0, 1), repeat=3)]
    sat8 = [((0, 1, 2), k) for k in product((0, 1), repeat=3) if k != (0, 1, 0)] + [((3, 4, 5), (0, 0, 0))]

    def ledger(formula):
        scores = [sum(1 for vs, k in formula if clause_sat(w, vs, k)) for w in range(64)]
        return scores, sum(scores)

    us, ut = ledger(unsat8)
    ss, st = ledger(sat8)
    A.check("38.63-C21 Phi_UNSAT: 448/512 = 7/8; all 64 states score 7/8; 0 states at 8/8; max 7/8",
            (448, F(7, 8), 64, 0, F(7, 8)),
            (ut, F(ut, 512), us.count(7), us.count(8), F(max(us), 8)))
    spec = {s: ss.count(s) for s in sorted(set(ss), reverse=True)}
    A.check("38.63-C22 Phi_SAT: spectrum [8/8 x 7, 7/8 x 50, 6/8 x 7], 56 + 350 + 42 = 448, 448/512 = 7/8",
            ({8: 7, 7: 50, 6: 7}, 448, F(7, 8)), (spec, 8 * 7 + 7 * 50 + 6 * 7, F(st, 512)))
    A.check("38.63-C23 P_check(42) = 8/8 = 1; 42 has low bits (0,1,0) and high bits (1,0,1)",
            (F(1), (0, 1, 0), (1, 0, 1)), (F(ss[42], 8), C.pattern(42, (0, 1, 2)), C.pattern(42, (3, 4, 5))))
    A.check("38.63-C23b states reaching 8/8 in Phi_SAT (the page names 42 as the witness; it is one of these)",
            frozenset({10, 18, 26, 34, 42, 50, 58}), frozenset(w for w in range(64) if ss[w] == 8))
    A.check("38.63-C24 max >= average 7/8 in both instances", (True, True),
            (F(max(us), 8) >= F(ut, 512), F(max(ss), 8) >= F(st, 512)))

    # C25 Hastad gap arithmetic
    grid = [F(k, 1000) for k in range(1, 125)]
    A.check("38.63-C25 1 - eps > 7/8 + eps exactly when eps < 1/16 (grid of 124 rationals in (0, 1/8))",
            True, all((1 - e > F(7, 8) + e) == (e < F(1, 16)) for e in grid))
    A.check("38.63-C25b soundness 7/8 + eps < 1 and gap 1/8 - eps > 0 for eps in (0, 1/8); gap tends to 1/8",
            (True, F(1, 8)), (all(F(7, 8) + e < 1 for e in grid), 1 - F(7, 8)))
    return A.report()


if __name__ == "__main__":
    C.selftest_f4()
    C.run(main)
