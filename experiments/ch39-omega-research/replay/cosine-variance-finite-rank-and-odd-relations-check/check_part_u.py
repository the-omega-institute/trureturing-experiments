"""Part U of the recheck: theorem 17 (reading-time lower bound from near
odd-sum relations) evaluated on actual zeta ordinates.

For a given noise level eta and target worst error E = e * sqrt(L eta) it searches
tuples gamma_c ~ a_1 + a_2 + a_3 of actual ordinates (p = 3) of three shapes:
  pair   (b, b, b)   -- the pairs of archived theorem 10 (reproduces its numbers)
  2a+b   (a, a, b)
  a+b+d  (a, b, d)   distinct parts allowed
and reports the largest lower bound (2 eta / c_E - S_3) / delta on the maximal
reading time.  Candidates are found in float64, the winners are recomputed with
40-digit mpmath from 128-bit flint ordinates.

Imported by run_check.py; also runs alone (python3 check_part_u.py [--deep]).
"""
import sys
import time

import mpmath as mp
import numpy as np
from flint import acb, ctx

ctx.prec = 128
mp.mp.dps = 40
G1 = mp.mpf("14.134725141734693790457251983562")
M4 = mp.mpf(73653)
L = M4 - G1**4
S3 = 8 / (3 * mp.sqrt(3))


def zeros_range(n0, count):
    out = []
    step = 400
    i = n0
    while i < n0 + count:
        k = min(step, n0 + count - i)
        out.extend(z.imag for z in acb.zeta_zeros(i, k))
        i += k
    return out


def bound_mp(gc, parts, E, eta):
    """Theorem 17 lower bound on T for one tuple, or None if a hypothesis fails."""
    p = len(parts)
    m1 = sum(parts) / p
    m2 = sum(x * x for x in parts) / p
    D2 = (gc - m1) * (gc + m1 - 2 * G1)
    D1 = gc * gc - m2 - 2 * G1 * (gc - m1)
    if gc < 23 or D1 <= 0 or D1 * D1 <= 8 * E * D2:
        return None
    # smaller root of c D1 - c^2 D2 = 2E, written without cancellation:
    # (D1 - sqrt(D1^2 - 8 E D2)) / (2 D2) = 4 E / (D1 + sqrt(D1^2 - 8 E D2))
    cE = 4 * E / (D1 + mp.sqrt(D1 * D1 - 8 * E * D2))
    ca = L / (gc**4 - G1**4)
    if not (cE < ca and ca <= D1 / (2 * D2)):
        return None
    num = 2 * eta / cE - S3
    delta = abs(gc - sum(parts))
    if num <= 0:
        return None
    return num / delta, delta, num, cE, ca


def bound_np(gc, s, q, E, eta, g, Lf, S3f):
    """Vectorised float version.  s = sum of parts, q = sum of squares of parts (p = 3)."""
    m1 = s / 3
    m2 = q / 3
    D2 = (gc - m1) * (gc + m1 - 2 * g)
    D1 = gc * gc - m2 - 2 * g * (gc - m1)
    disc = D1 * D1 - 8 * E * D2
    ok = (D1 > 0) & (disc > 0)
    cE = np.where(ok, 4 * E / (D1 + np.sqrt(np.where(ok, disc, 1.0))), np.inf)  # same root, no cancellation
    ca = Lf / (gc**4 - g**4)
    ok &= (cE < ca) & (ca <= D1 / (2 * D2))
    num = 2 * eta / cE - S3f
    ok &= num > 0
    delta = np.abs(gc - s)
    return np.where(ok, num / np.maximum(delta, 1e-300), -1.0)


def search(eta, e_list, Zlow, Zc, report_rows):
    g, Lf, S3f = float(G1), float(L), float(S3)
    zl = np.array([float(x.mid()) for x in Zlow])
    zc = np.array([float(x.mid()) for x in Zc])
    results = {}
    for e in e_list:
        E = e * float(mp.sqrt(L * eta))
        best = {"pair": (-1, None), "2a+b": (-1, None), "a+b+d": (-1, None)}
        for ic, c in enumerate(zc):
            # ideal tuple test: skip c where even (c/3, c/3, c/3) fails the hypotheses
            ideal = bound_np(np.array([c]), np.array([c * (1 - 1e-9)]), np.array([c * c / 3]), E * 0.999, eta, g, Lf, S3f)
            if ideal[0] < 0:
                continue
            # pairs
            j = np.searchsorted(zl, c / 3)
            for jj in (j - 1, j):
                if 0 <= jj < len(zl):
                    b = zl[jj]
                    v = bound_np(np.array([c]), np.array([3 * b]), np.array([3 * b * b]), E, eta, g, Lf, S3f)[0]
                    if v > best["pair"][0]:
                        best["pair"] = (v, (ic, (jj, jj, jj)))
            lo, hi = np.searchsorted(zl, 0.2 * c), np.searchsorted(zl, 0.47 * c)
            A = np.arange(lo, hi)
            # 2a+b
            tgt = c - 2 * zl[A]
            jb = np.clip(np.searchsorted(zl, tgt), 1, len(zl) - 1)
            for cand in (jb - 1, jb):
                v = bound_np(c, 2 * zl[A] + zl[cand], 2 * zl[A]**2 + zl[cand]**2, E, eta, g, Lf, S3f)
                k = int(np.argmax(v))
                if v[k] > best["2a+b"][0]:
                    best["2a+b"] = (v[k], (ic, (int(A[k]), int(A[k]), int(cand[k]))))
            # a+b+d with a <= b <= d: loop over a, vectorise over b
            for ka in range(np.searchsorted(zl, 0.19 * c), len(zl)):
                a = zl[ka]
                if a > c / 3:
                    break
                kb_hi = np.searchsorted(zl, (c - a) / 2, side="right")
                if kb_hi <= ka:
                    continue
                B = np.arange(ka, kb_hi)
                b_ = zl[B]
                jd = np.clip(np.searchsorted(zl, c - a - b_), 1, len(zl) - 1)
                for cand in (jd - 1, jd):
                    d_ = zl[cand]
                    v = bound_np(c, a + b_ + d_, a * a + b_**2 + d_**2, E, eta, g, Lf, S3f)
                    k = int(np.argmax(v))
                    if v[k] > best["a+b+d"][0]:
                        best["a+b+d"] = (v[k], (ic, (ka, int(B[k]), int(cand[k]))))
        # recompute winners with mpmath from the 128-bit ordinates
        res = {}
        for kind, (v, idx) in best.items():
            if idx is None or v <= 0:
                res[kind] = None
                continue
            ic, (i1, i2, i3) = idx
            gc = mp.mpf(Zc[ic].mid().str(40, radius=False))
            parts = [mp.mpf(Zlow[i].mid().str(40, radius=False)) for i in (i1, i2, i3)]
            out = bound_mp(gc, parts, mp.mpf(e) * mp.sqrt(L * eta), mp.mpf(eta))
            res[kind] = (out, v, ic, (i1, i2, i3), gc, parts)
        results[e] = res
    return results


def run(report, deep=False):
    t0 = time.time()
    cases = [(mp.mpf(10)**-10, (2100, (3440, 160)))]
    if deep:
        cases.append((mp.mpf(10)**-12, (None, None)))
    archived = {0.501: (0.2253, 933, 3499), 0.503: (0.02356, 931, 3492)}
    archived_deep = {0.501: (2.609, 3718, 13373), 0.503: (1.680, 3718, 13373)}
    for eta, spec in cases:
        if spec[0] is not None:
            nlow, (nc0, ncc) = spec
            Zlow = zeros_range(1, nlow)
            Zc = zeros_range(nc0, ncc)
            off_low, off_c = 1, nc0
        else:
            Zlow = zeros_range(2000, 5400)
            Zc = zeros_range(13250, 200)
            off_low, off_c = 2000, 13250
        res = search(float(eta), (0.501, 0.503), Zlow, Zc, None)
        for e, r in res.items():
            rows = []
            okall = True
            for kind in ("pair", "2a+b", "a+b+d"):
                if r[kind] is None or r[kind][0] is None:
                    rows.append("%s: none" % kind)
                    continue
                (Tlb, delta, num, cE, ca), vf, ic, ids, gc, parts = r[kind]
                tol = max(1e-6, 20 * float(gc) * 2.0**-52 / float(delta))  # float64 error of delta relative to delta
                okall &= abs(float(Tlb) - vf) <= tol * abs(vf)
                rows.append("%s: T >= %s (gamma_%d ~ %s, delta = %s)" % (
                    kind, mp.nstr(Tlb, 6), ic + off_c,
                    " + ".join("gamma_%d" % (i + off_low) for i in ids), mp.nstr(delta, 4)))
                r[kind] = (Tlb, ids, ic)
            arch = archived if spec[0] is not None else archived_deep
            if e in arch:
                lbp = r["pair"][0] if r["pair"] else None
                okall &= lbp is not None and abs(float(lbp) - arch[e][0]) <= 1e-3 * arch[e][0] + 2e-4
                okall &= r["pair"][2] + off_c == arch[e][2] and r["pair"][1][0] + off_low == arch[e][1]
            report(okall, "U[eta=%s, E=%.3f sqrt(L eta)] theorem 17 on actual ordinates (float search, 40-digit recheck): %s"
                   % (mp.nstr(eta, 2), e, "; ".join(rows)))
    report(True, "U timing: %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    fails = []

    def report(ok, msg):
        print(("[ok] " if ok else "[FAIL] ") + msg, flush=True)
        if not ok:
            fails.append(msg)
    run(report, deep="--deep" in sys.argv)
    print("RESULT: as stated" if not fails else "RESULT: FAILED")
    sys.exit(1 if fails else 0)
