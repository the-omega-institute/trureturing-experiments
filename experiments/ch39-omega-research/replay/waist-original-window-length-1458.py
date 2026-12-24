#!/usr/bin/env python3
"""Exact replay: the lag-363 original observation window has no word of length 1458 with c = 2.

Claim checked here (c = 2, weight w = 58):
  there is no set D in Z/1458Z with |D| = 58 such that
      A(j) = #{i in D : i + j in D} = 2 + 4(7 - j)   for 1 <= j <= 6,
      A(j) = 2                                      for 7 <= j <= 363.
  Lags 364..1094 are unconstrained.

The derivation of every relaxation step is in the accompanying note
waist-original-window-length-1458.md.  This program checks the computational
parts exactly (integer arithmetic; the LP solver only proposes dual vectors,
whose bounds are then re-derived in integers):

  1. enumerate every 6-connected block type that respects the internal caps;
  2. verify the fixed global dual certificate (scaled by 88): dual feasibility
     on every block type, dual objective 277/2, waste budget 9/2;
  3. split on the multiset of blocks that contain 7 consecutive points and
     bound every residual integer program by an exact dual bound below the
     required value; the case with three such blocks also uses the
     window-tiling lemma of the note.

Usage (from the experiments repository root):
  python3 experiments/ch39-omega-research/replay/waist-original-window-length-1458.py
Controls (each must fail):
  --corrupt=dual      move 1/88 of the price of distance 6 to distance 8
                      (dual objective unchanged, one block gets positive reduced cost)
  --corrupt=no-lemma  drop the window-tiling lemma in the case of three run blocks
  --corrupt=cap       require A(7) = 3 instead of 2
Only the Python standard library, numpy and scipy are used.
The last line is "RESULT: as stated" exactly when every check passes.
"""
import itertools
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from scipy.spatial import ConvexHull


def fail(msg):
    print("FAIL:", msg)
    print("RESULT: FAILED")
    sys.exit(1)


CORRUPT = None
for arg in sys.argv[1:]:
    if arg.startswith("--corrupt="):
        CORRUPT = arg.split("=", 1)[1]
    else:
        fail("unknown argument " + arg)
if CORRUPT not in (None, "dual", "no-lemma", "cap"):
    fail("unknown corruption " + str(CORRUPT))
if CORRUPT:
    print("CONTROL RUN with corrupted input:", CORRUPT)

T0 = time.time()
L, C, WIN, G = 1458, 2, 363, 6
W = 56 + C
CLUMP = WIN + 1          # two equal triples in different blocks lie >= 364 apart


def A(d):
    """Required autocorrelation for 1 <= d <= WIN."""
    if CORRUPT == "cap" and d == 7:
        return C + 1
    return C + 4 * (7 - d) if d <= 6 else C


# ---------------------------------------------------------------- stated values
EXPECT = {
    "nodes": 485665,            # all block types, sizes 1..13
    "blocks3": 485658,          # block types with >= 3 points
    "max_size": 13,
    "max_diam": 55,
    "cands": 10899,             # reduced cost >= -9/2
    "run7_cands": 24,
    "cases": {0: 1, 1: 24, 2: 38, 3: 38, 4: 0},
}

# ---------------------------------------------------------------- 0. basic facts
if not W * G < L:
    fail("weight * 6 >= L, a gap >= 7 is not forced")
if not (G * (W - 1) <= WIN and G * (W - 1) < L // 2):
    fail("block diameter bound exceeds the window")
SHORT_SUM = sum(A(d) for d in range(1, 7))
NEED = 2 * SHORT_SUM - W            # sum over blocks of v_B = 2*short(B) - |B|
print("weight", W, "short pairs", SHORT_SUM, "need sum v =", NEED)
if not 5 * CLUMP > L:
    fail("five clumps would fit")
if not 4 * (CLUMP + 4) > L:
    fail("four blocks with a run of 7 would fit")

# integer points of the per-shape budget set and validity of the three facets
FAC = [((1, 2, 2, 2, 2, 2, 2), 6), ((3, 3, 3, 4, 4, 4, 4), 12), ((4, 5, 6, 6, 6, 6, 6), 18)]


def budget_points(R):
    return [N for N in itertools.product(range(5), repeat=7)
            if sum(n * (CLUMP + s) for s, n in enumerate(N)) <= R]


P0 = budget_points(L)
print("budget set points", len(P0))
for coef, rhs in FAC:
    m = max(sum(cf * n for cf, n in zip(coef, N)) for N in P0)
    if m != rhs:
        fail("facet %s <= %d is not tight/valid (max %d)" % (coef, rhs, m))

# ---------------------------------------------------------------- 1. dual certificate
SCALE = 88
PD = {4: 124, 5: 182, 6: 264, 7: 394, 8: 4}               # 88 * price of distance row d
PS = {((1, 2), 1): 88, ((1, 3), 1): 88, ((2, 3), 1): 88,   # 88 * price of (shape, facet)
      ((1, 4), 2): 35, ((3, 4), 2): 35,
      ((2, 4), 0): 144, ((2, 5), 0): 82, ((3, 5), 0): 66, ((3, 5), 2): 4}
if CORRUPT == "dual":            # same dual objective, but no longer dual feasible
    PD[6], PD[8] = 263, 7
if min(list(PD.values()) + list(PS.values())) < 0:
    fail("negative dual price")
OBJ88 = sum(p * A(d) for d, p in PD.items()) + sum(p * FAC[f][1] for (T, f), p in PS.items())
WASTE88 = OBJ88 - NEED * SCALE
print("dual objective = %d/88 = %.4f, waste budget = %d/88 = %.4f" % (OBJ88, OBJ88 / 88, WASTE88, WASTE88 / 88))
if OBJ88 * 2 != 277 * SCALE:
    fail("dual objective is not 277/2")

SHAPES = sorted({T for (T, f) in PS})
PS_LIST = [(T, f, p) for (T, f), p in PS.items()]

# ---------------------------------------------------------------- 2. enumeration
MAXC = G * (W - 1) + 1
acount = [0] * (MAXC + 1)
inb = [False] * (MAXC + 1)
pts = [0]
inb[0] = True
occ = {T: [] for T in SHAPES}
state = {"short": 0, "pd": 0}
stat = {"nodes": 0, "blocks3": 0, "max_rc": None, "max_size": 0, "max_diam": 0}
cands = {}


def visit():
    n = len(pts)
    stat["nodes"] += 1
    stat["max_size"] = max(stat["max_size"], n)
    stat["max_diam"] = max(stat["max_diam"], pts[-1])
    if n >= 3:
        stat["blocks3"] += 1
        v = 2 * state["short"] - n
        price = state["pd"]
        for T, f, p in PS_LIST:
            o = occ[T]
            if o:
                s = o[-1] - o[0]
                if s > 6:
                    fail("shape span above 6 in %s" % (pts,))
                price += p * FAC[f][0][s]
        rc = SCALE * v - price
        if stat["max_rc"] is None or rc > stat["max_rc"]:
            stat["max_rc"] = rc
        if rc >= -WASTE88:
            cands[tuple(pts)] = rc
    last = pts[-1]
    for g in range(1, G + 1):
        q = last + g
        ok = True
        ch = []
        for p in pts:
            d = q - p
            acount[d] += 1
            ch.append(d)
            if acount[d] > A(d):
                ok = False
        if ok and n < W:
            ds = sum(1 for d in ch if d <= 6)
            dp = sum(PD.get(d, 0) for d in ch)
            new = [T for T in SHAPES if q - T[1] >= 0 and inb[q - T[1]] and inb[q - T[1] + T[0]]]
            for T in new:
                occ[T].append(q - T[1])
            state["short"] += ds
            state["pd"] += dp
            pts.append(q)
            inb[q] = True
            visit()
            inb[q] = False
            pts.pop()
            state["short"] -= ds
            state["pd"] -= dp
            for T in new:
                occ[T].pop()
        for d in ch:
            acount[d] -= 1


visit()
print("enumeration: %d block types (%d with >= 3 points), max size %d, max diameter %d, %.1fs"
      % (stat["nodes"], stat["blocks3"], stat["max_size"], stat["max_diam"], time.time() - T0))
for key in ("nodes", "blocks3", "max_size", "max_diam"):
    if stat[key] != EXPECT[key]:
        fail("%s = %d, stated %d" % (key, stat[key], EXPECT[key]))
print("max reduced cost (x88):", stat["max_rc"])
if stat["max_rc"] > 0:
    fail("dual certificate infeasible: a block has positive reduced cost")
if stat["max_rc"] != 0:
    fail("dual certificate is not tight (max reduced cost %d)" % stat["max_rc"])
print("candidates with reduced cost >= -9/2:", len(cands))
if len(cands) != EXPECT["cands"]:
    fail("candidate count %d, stated %d" % (len(cands), EXPECT["cands"]))


# ---------------------------------------------------------------- 3. full statistics of candidates
def block_stats(B):
    a = {}
    for x, y in itertools.combinations(B, 2):
        a[y - x] = a.get(y - x, 0) + 1
    oc = {}
    for t in itertools.combinations(B, 3):
        oc.setdefault((t[1] - t[0], t[2] - t[0]), []).append(t[0])
    span = {T: max(u) - min(u) for T, u in oc.items()}
    S = set(B)
    return {
        "B": B,
        "a": a,
        "span": span,
        "v": 2 * sum(a.get(d, 0) for d in range(1, 7)) - len(B),
        "run7": any(all(x + i in S for i in range(7)) for x in B),
        "sparse": all(B[i + 2] - B[i] >= 7 for i in range(len(B) - 2)),
    }


CS = [block_stats(B) for B in sorted(cands)]
for st in CS:
    if any(s > 6 for s in st["span"].values()):
        fail("span above 6 in candidate %s" % (st["B"],))
    if any(st["a"][d] > A(d) for d in st["a"]):
        fail("cap violated in candidate %s" % (st["B"],))
    # independent recomputation of the reduced cost
    price = sum(PD.get(d, 0) * k for d, k in st["a"].items())
    for T, f, p in PS_LIST:
        if T in st["span"]:
            price += p * FAC[f][0][st["span"][T]]
    st["rc"] = SCALE * st["v"] - price
    if st["rc"] != cands[st["B"]]:
        fail("reduced cost mismatch for %s" % (st["B"],))
BIG = [st for st in CS if st["run7"]]
LIGHT = [st for st in CS if not st["run7"]]
print("candidates containing 7 consecutive points:", len(BIG))
if len(BIG) != EXPECT["run7_cands"]:
    fail("run-7 candidate count %d, stated %d" % (len(BIG), EXPECT["run7_cands"]))

# ---------------------------------------------------------------- 4. residual integer programs
HULL = {}


def hull(R):
    """Valid inequalities (coef, rhs) for {N in Z^7, N >= 0 : sum N_s (364+s) <= R}."""
    if R in HULL:
        return HULL[R]
    P = budget_points(R)
    kmax = max(sum(N) for N in P)
    res = set()
    if kmax <= 1:
        res.add(((1,) * 7, kmax))
    else:
        try:
            H = ConvexHull(np.array(P, float))
            for eq in H.equations:
                nrm, off = eq[:-1], eq[-1]
                if all(nrm <= 1e-9):
                    continue
                m = max(abs(nrm).max(), 1e-12)
                vv, oo = nrm / m, -off / m
                for den in range(1, 400):
                    iv, io = np.round(vv * den), np.round(oo * den)
                    if np.allclose(iv, vv * den, atol=1e-6) and abs(io - oo * den) < 1e-6:
                        res.add((tuple(int(x) for x in iv), int(io)))
                        break
        except Exception:
            res.add(((1,) * 7, kmax))
    res = sorted(res)
    for coef, rhs in res:          # exact validity on every integer point
        if any(sum(cf * n for cf, n in zip(coef, N)) > rhs for N in P):
            fail("invalid hull inequality for R=%d" % R)
    HULL[R] = res
    return res


def caps_ok(mu):
    tot, bud = {}, {}
    for st in mu:
        for d, k in st["a"].items():
            tot[d] = tot.get(d, 0) + k
        for T, s in st["span"].items():
            bud[T] = bud.get(T, 0) + CLUMP + s
    return all(k <= A(d) for d, k in tot.items()) and all(b <= L for b in bud.values())


SBIT = 1 << 30


def residual_bound(mu, lemma):
    capd = {d: A(d) for d in range(1, WIN + 1)}
    used = {}
    vmu = 0
    for st in mu:
        for d, k in st["a"].items():
            capd[d] -= k
        for T, s in st["span"].items():
            used[T] = used.get(T, 0) + CLUMP + s
        vmu += st["v"]
    need = NEED - vmu
    rows, ri, ci, data, vals, colrows = {}, [], [], [], [], []

    def row(key):
        if key not in rows:
            rows[key] = len(rows)
        return rows[key]

    for st in LIGHT:
        if lemma and not st["sparse"]:
            continue
        if any(k > capd[d] for d, k in st["a"].items()):
            continue
        if any(used.get(T, 0) + CLUMP + s > L for T, s in st["span"].items()):
            continue
        j = len(vals)
        vals.append(st["v"])
        ent = []
        for d, k in st["a"].items():
            ent.append((row(("d", d)), k))
        dent = list(ent)               # distance rows: nonnegative coefficients
        for T, s in st["span"].items():
            for f, (coef, rhs) in enumerate(hull(L - used.get(T, 0))):
                if coef[s]:
                    ent.append((row(("s", T, f, rhs)), coef[s]))
        for r, k in ent:
            ri.append(r)
            ci.append(j)
            data.append(k)
        colrows.append(dent)
    if not vals:
        return 0.0, 0, need
    cap = np.zeros(len(rows), dtype=np.int64)
    for key, r in rows.items():
        cap[r] = capd[key[1]] if key[0] == "d" else key[3]
    if cap.min() < 0:
        fail("negative residual capacity")
    M = csc_matrix((np.array(data, dtype=np.int64), (ri, ci)), shape=(len(rows), len(vals)))
    v = np.array(vals, dtype=np.int64)
    res = linprog(-v.astype(float), A_ub=M.astype(float), b_ub=cap.astype(float),
                  bounds=(0, None), method="highs")
    if res.status != 0:
        fail("LP solver status %d" % res.status)
    pi = np.maximum(-res.ineqlin.marginals, 0.0)
    pint = np.ceil(pi * SBIT).astype(np.int64)          # any nonnegative integers are allowed
    if pint.min() < 0 or pint.max() >= (1 << 40):
        fail("dual out of range for the exact int64 check")
    colabs = int(abs(M).sum(axis=0).max())
    if (colabs + int(abs(v).max()) + 1) * int(pint.max() + SBIT) >= (1 << 62):
        fail("int64 range not guaranteed for the exact check")
    red = v * SBIT - M.T.dot(pint)                       # exact reduced costs (x SBIT)
    # x_j <= U_j for every integer feasible x, from distance rows only
    U = np.array([min(int(cap[r]) // k for r, k in dent) for dent in colrows], dtype=np.int64)
    if int(np.maximum(red, 0).max(initial=0)) * int(U.max()) * len(U) >= (1 << 62) or \
            int(pint.max()) * int(cap.max()) * len(cap) >= (1 << 62):
        fail("int64 range not guaranteed for the bound")
    bound = int(pint.dot(cap)) + int(np.maximum(red, 0).dot(U))
    return -res.fun, bound, need


worst = {}
total_cases = 0
for k in (3, 2, 1, 0, 4):
    n_case = 0
    worst_k = None
    for mu in itertools.combinations_with_replacement(range(len(BIG)), k):
        mu = [BIG[i] for i in mu]
        if -sum(st["rc"] for st in mu) > WASTE88:
            continue
        if not caps_ok(mu):
            continue
        n_case += 1
        lp, bound, need = residual_bound(mu, lemma=(k == 3 and CORRUPT != "no-lemma"))
        gap = bound / SBIT - need
        if worst_k is None or gap > worst_k:
            worst_k = gap
        if not bound < need * SBIT:
            fail("case %s not excluded: exact bound %.6f, need %d (LP %.6f)"
                 % ([st["B"] for st in mu], bound / SBIT, need, lp))
    total_cases += n_case
    worst[k] = worst_k
    print("k = %d blocks with a run of 7: %d cases, all excluded, max(bound - need) = %s, %.1fs"
          % (k, n_case, "n/a" if worst_k is None else "%.4f" % worst_k, time.time() - T0))
    if n_case != EXPECT["cases"][k]:
        fail("case count for k=%d is %d, stated %d" % (k, n_case, EXPECT["cases"][k]))
print("residual cases checked:", total_cases)
print("conclusion: no word for c = 2 (weight 58) on the lag-363 window of length 1458")
print("time %.1fs" % (time.time() - T0))
print("RESULT: as stated")
