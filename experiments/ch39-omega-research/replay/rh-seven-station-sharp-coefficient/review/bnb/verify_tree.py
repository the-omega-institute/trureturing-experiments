"""Second reader: proof pass, checks a branch-and-bound tree (boxes and multipliers; how they were found is irrelevant).

Statement proved for main mode: with t1 = 493693/1562500 and P = [-t1,t1]^20 cut by the ten half-spaces q^T K q >= 0
(cuts.json) and phi_int.eps <= c (cap.json), the sum of the three smallest eigenvalues of K(eps) is > 0 on P.

Checks: (1) the leaves cover the cube (binary splits, every split value strictly inside);
(2) each leaf carries multipliers nu_j >= 0 (doubles, i.e. exact dyadic rationals) for the INTEGER rows;
(3) at each of the 2^20 vertices of each leaf the shifted matrix passes the verified LDL^T (verify.cpp);
(4) spot check in exact rational arithmetic with core.three_sum_positive on random vertices.
usage: python3 verify_tree.py <tree.json> <threads> [random exact samples per leaf]
"""
import sys, os, json, time, ctypes, random
from fractions import Fraction as Fr
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import core as c, cert as D

LIB = ctypes.CDLL(os.path.join(HERE, "verify.so"))
PD = ctypes.POINTER(ctypes.c_double); PI = ctypes.POINTER(ctypes.c_int)
LIB.verify_box.restype = ctypes.c_int64
LIB.verify_box.argtypes = [PD, PD, PD, PD, ctypes.c_double, ctypes.c_double, PI, PI, PI, PD, ctypes.c_int, ctypes.c_int, PD, PD]
dp = lambda a: a.ctypes.data_as(PD)
ip = lambda a: a.ctypes.data_as(PI)
TK2 = np.array(c.TKU, dtype=float).ravel()
P1, Q1 = 493693, 1562500
SHIFT = 1e-8

# D3 as list of (row, col, sign, index of the upper entry of K); lower triangle only
ent = []
for (r, cc), L in c._WT.items():
    for (row, col, sg) in L:
        if row >= col:
            ent.append((row, col, c.UPI[(min(r, cc), max(r, cc))], float(sg)))
R_ = np.array([e[0] for e in ent], dtype=np.int32); C_ = np.array([e[1] for e in ent], dtype=np.int32)
E_ = np.array([e[2] for e in ent], dtype=np.int32); S_ = np.array([e[3] for e in ent], dtype=float)


def check_entry_list():
    """the list reproduces core.derivation3 exactly on the 21 basis matrices"""
    for n, (a, b) in enumerate(c.UP):
        U = [0] * 21; U[n] = 1
        Q = c.derivation3(c.full_from_upper(U))
        W = [[0] * 20 for _ in range(20)]
        for (row, col, e, sg) in ent:
            W[row][col] += int(sg) * U[e]
        assert all(W[i][j] == Q[i][j] for i in range(20) for j in range(i + 1))
        assert all(Q[i][j] == Q[j][i] for i in range(20) for j in range(20))


CAP = None                                     # set in main: the tree's own cap if it carries one, else the author's cap.json


def integer_rows(names):
    """integer rows a.eps <= b in the variable eps (b integer)"""
    cuts = json.load(open(D.AUTHOR + "cuts.json")); cap = CAP
    rows = {}
    for n, q in enumerate(cuts):
        rows["c%d" % n] = c.cut_from_q(q)
    rows["cap"] = ([cap["c_den"] * x for x in cap["phi_int"]], cap["c_num"])
    return [rows[k] for k in names]


def scale_used_in_search(names):
    cuts = json.load(open(D.AUTHOR + "cuts.json")); cap = CAP
    out = {}
    for n, q in enumerate(cuts):
        a, b = c.cut_from_q(q); out["c%d" % n] = float(max(abs(x) for x in a))
    out["cap"] = float(max(abs(x) for x in cap["phi_int"]) * cap["c_den"])
    return [out[k] for k in names]


def names_line(n):
    return " ".join(n)


def leaves(tree, grid):
    st = [(tree, [-grid] * 20, [grid] * 20)]
    while st:
        nd, lo, hi = st.pop()
        assert nd is not None, "open node"
        if nd[0] == "s":
            _, m, k, a, b = nd
            assert isinstance(m, int) and 0 <= m < 20 and isinstance(k, int) and lo[m] < k < hi[m]
            h = hi[:]; h[m] = k
            l = lo[:]; l[m] = k
            st.append((b, l, hi)); st.append((a, lo, h))
        else:
            yield nd, lo, hi


def main():
    global CAP
    J = json.load(open(sys.argv[1])); NT = int(sys.argv[2])
    CAP = J.get("capdata") or json.load(open(D.AUTHOR + "cap.json"))
    if "capdata" in J:
        import local_values as LV
        gap = (LV.phi_star - Fr(CAP["c_num"], CAP["c_den"])) / 10 ** 5
        print("own cap: gap %.6f, X_cap %.6f < rho_loc %.6f : %s" % (float(gap), float(LV.xcap(gap)), float(LV.rho), LV.xcap(gap) < LV.rho))
        assert 0 < gap and LV.xcap(gap) < LV.rho and CAP["phi_int"] == json.load(open(D.AUTHOR + "cap.json"))["phi_int"]
    print("half-spaces:", names_line(J["names"]))
    NS = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    names, grid = J["names"], J["grid"]
    check_entry_list()
    rows = integer_rows(names); sc = scale_used_in_search(names)
    A = [[float(x) for x in r[0]] for r in rows]
    rng = random.Random(11)
    t0 = time.time(); nl = 0; vol = Fr(0); minp = 9e99; smax = 0.0; exact = 0; ninf = 0
    tot = 0; last = t0; allok = True
    for nd, lo, hi in leaves(J["tree"], grid):
        nl += 1
        v = Fr(1)
        for m in range(20):
            v *= Fr(hi[m] - lo[m], 2 * grid)
        vol += v
        if nd[0] == "i":
            a, b = rows[names.index(nd[1])]
            mn = sum(Fr(P1, Q1 * grid) * (x * lo[m] if x > 0 else x * hi[m]) for m, x in enumerate(a))
            allok &= mn > b; ninf += 1
            continue
        mu = [float.fromhex(x) for x in nd[1]]
        nu = [max(0.0, x) / s for x, s in zip(mu, sc)]          # any nonnegative doubles are admissible
        assert len(nu) == len(rows) and all(x >= 0 and np.isfinite(x) for x in nu)
        # L_m and c0: computed exactly, then rounded to double (relative error 2^-53 per number)
        Lx = [sum((Fr(n_) * r[0][m] for n_, r in zip(nu, rows) if n_), Fr(0)) for m in range(20)]
        cx = sum((Fr(n_) * r[1] for n_, r in zip(nu, rows) if n_), Fr(0))
        L = np.array([float(x) for x in Lx]); c0 = float(cx)
        U = P1 / Q1 / grid
        l = np.array([k * U for k in lo]); h = np.array([k * U for k in hi])
        # everything of size <= 100, so the absolute error of s(w) is < 25 * 100 * 2^-52 * 3 < 1e-11
        assert np.abs(L).sum() * 0.32 + abs(c0) < 100
        mp = ctypes.c_double(); sm = ctypes.c_double()
        fail = LIB.verify_box(dp(TK2), dp(l), dp(h), dp(L), c0, SHIFT, ip(R_), ip(C_), ip(E_), dp(S_), len(ent), NT,
                              ctypes.byref(mp), ctypes.byref(sm))
        tot += 1 << 20
        if fail:
            allok = False
            print("LEAF FAILS", nl, fail, mp.value)
        minp = min(minp, mp.value); smax = max(smax, sm.value)
        # exact spot checks: f(w) + s(w) > 0  <=>  sum of three smallest eigenvalues of K + (s/3) I > 0
        for _ in range(NS):
            ep = [Fr(P1 * rng.choice((lo[m], hi[m])), Q1 * grid) for m in range(20)]
            s = sum((x * y for x, y in zip(Lx, ep)), Fr(0)) - cx
            U2 = c.twoK_upper(ep)
            for n, (a_, b_) in enumerate(c.UP):
                if a_ == b_:
                    U2[n] += 2 * s / 3
            if not c.three_sum_positive(c.integral(U2)):
                allok = False; print("EXACT CHECK FAILS", nl)
            exact += 1
        if time.time() - last > 30:
            last = time.time()
            print("leaves %d vertices %d volume %.6f min pivot %.3e time %.0f s" % (nl, tot, float(vol), minp, time.time() - t0), flush=True)
    allok &= vol == 1
    print("leaves %d (outside a half-space: %d) ; total volume of leaves / cube = %s ; vertices checked %d" % (nl, ninf, vol, tot))
    print("smallest pivot %.3e (shift %.0e already subtracted) ; max |s(w)| %.3f ; exact spot checks %d ; time %.0f s" % (minp, SHIFT, smax, exact, time.time() - t0))
    print("RESULT: as stated" if allok else "RESULT: FAIL")


main()
