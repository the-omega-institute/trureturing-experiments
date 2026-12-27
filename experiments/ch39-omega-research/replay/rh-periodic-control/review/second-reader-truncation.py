#!/usr/bin/env python3
"""Second reader: the superlevel truncation and the inequalities (I1), (I2), (I3), on random and on worst-case cycles.

Own implementation of the truncation (recursive splitting of superlevel components of a polyline). A search deforms
cycles so that each inequality becomes as tight as possible; the worst ones are recomputed with 50 digits.
All of this is numerical evidence for the written proof, not a proof.
Requires: Python 3, numpy, scipy and mpmath.
Last line: RESULT: as stated / RESULT: FAILED.   Exit status 0 / 1.
"""
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import lsq_linear
from scipy.sparse import diags


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

FAILED = []
rng = np.random.default_rng(230)
mp.mp.dps = 50


def check(text, value, note=""):
    ok = bool(value)
    if not ok:
        FAILED.append(text)
    print(("  ok    " if ok else "  FAIL  ") + text + (("   [" + note + "]") if note else ""), flush=True)


def must_fail(text, value):
    check("control, wrong statement is rejected: " + text, not value)


# ------------------------------------------------------------------ truncation of a polyline
def runs(points, y):
    """maximal pieces of the polyline where it is above y, each as a polyline with both ends at height y"""
    out, cur = [], None
    for (t0, s0), (t1, s1) in zip(points, points[1:]):
        if s0 > y:
            if cur is None:
                cur = [(t0, s0)]
            if s1 > y:
                cur.append((t1, s1))
            else:
                cut = t0 + (s0 - y) * (t1 - t0) / (s0 - s1)
                cur.append((cut, y))
                out.append(cur)
                cur = None
        elif s1 > y:
            cut = t0 + (y - s0) * (t1 - t0) / (s1 - s0)
            cur = [(cut, y), (t1, s1)]
    if cur is not None:
        out.append(cur)
    return out


def area(points, y):
    return sum((t1 - t0) * (s0 + s1 - 2 * y) / 2 for (t0, s0), (t1, s1) in zip(points, points[1:]))


def square(points, y):
    """integral of (s - y)^2"""
    return sum((t1 - t0) * ((s0 - y) ** 2 + (s0 - y) * (s1 - y) + (s1 - y) ** 2) / 3 for (t0, s0), (t1, s1) in zip(points, points[1:]))


def section(points, a, b, sqrt=None):
    """the polyline restricted to [a, b]"""
    val = lambda t: next(s0 + (s1 - s0) * (t - t0) / (t1 - t0) for (t0, s0), (t1, s1) in zip(points, points[1:]) if t0 <= t <= t1 and t1 > t0)
    return [(a, val(a))] + [(t, s) for t, s in points if a < t < b] + [(b, val(b))]


def keep(piece, y0, thr, sqrt):
    """piece: a retained component of {s > y0}, ends at height y0, excess at least thr.
    returns its plateaus as [left, right, height, removed area, removed square, assigned measure]"""
    W0 = piece[-1][0] - piece[0][0]
    E0 = area(piece, y0)
    y1 = min(s for _, s in piece[1:-1])
    g = (piece[1][0] - piece[0][0]) / (piece[1][1] - y0) + (piece[-1][0] - piece[-2][0]) / (piece[-2][1] - y0)
    dy = y1 - y0
    if E0 - W0 * dy + g * dy * dy / 2 <= thr:            # the excess falls to the threshold before the next split
        z = 2 * (E0 - thr) / (W0 + sqrt(abs(W0 * W0 - 2 * g * (E0 - thr))))
        z = min(z, dy)
        top = y0 + z
        L = piece[0][0] + (piece[1][0] - piece[0][0]) * z / (piece[1][1] - y0)
        Rr = piece[-1][0] - (piece[-1][0] - piece[-2][0]) * z / (piece[-2][1] - y0)
        inner = [(L, top)] + piece[1:-1] + [(Rr, top)]
        return [[L, Rr, top, area(inner, top), square(inner, top), z]]
    L = piece[0][0] + (piece[1][0] - piece[0][0]) * dy / (piece[1][1] - y0)
    Rr = piece[-1][0] - (piece[-1][0] - piece[-2][0]) * dy / (piece[-2][1] - y0)
    plats, left, rem, sq = [], L, 0 * y0, 0 * y0
    inner = [(L, y1)] + [p for p in piece[1:-1] if L < p[0] < Rr] + [(Rr, y1)]
    for sub in runs(inner, y1):
        a = area(sub, y1)
        if a >= thr:
            if sub[0][0] > left:
                plats.append([left, sub[0][0], y1, rem, sq, 0 * y0])
            plats += keep(sub, y1, thr, sqrt)
            left, rem, sq = sub[-1][0], 0 * y0, 0 * y0
        else:
            rem, sq = rem + a, sq + square(sub, y1)
    if Rr > left:
        plats.append([left, Rr, y1, rem, sq, 0 * y0])
    highest = max(p[2] for p in plats)
    next(p for p in plats if p[2] == highest)[5] += dy    # leftmost highest plateau receives the levels (y0, y1)
    return plats


def truncate(points, thr, sqrt):
    plats = []
    for piece in runs(points, points[0][1] * 0):
        a = area(piece, 0)
        if a >= thr:
            plats += keep(piece, points[0][1] * 0, thr, sqrt)
        else:
            plats.append([piece[0][0], piece[-1][0], 0 * a, a, square(piece, 0), 0 * a])
    return plats


def quantities(t, x, B, c, sqrt):
    """everything about x alone; t, x are node lists, x = 0 at both ends"""
    ell = t[-1] - t[0]
    # insert the crossings of the height c, then s = (x-c)_+ is again a polyline
    pts = []
    for (t0, x0), (t1, x1) in zip(zip(t, x), zip(t[1:], x[1:])):
        pts.append((t0, x0))
        if (x0 - c) * (x1 - c) < 0:
            pts.append((t0 + (c - x0) * (t1 - t0) / (x1 - x0), c))
    pts.append((t[-1], x[-1]))
    spts = [(a, max(b - c, 0 * c)) for a, b in pts]
    kpts = [(a, max(c - b, 0 * c)) for a, b in pts]
    pl = truncate(spts, B * B, sqrt)
    j = sum(p[3] for p in pl) / ell
    d = sum(p[5] for p in pl) / ell
    k = area(kpts, 0) / ell
    out = dict(ell=ell, j=j, d=d, k=k, mu=area(pts, 0) / ell, x2=square(pts, 0) / ell, plats=pl, spts=spts,
               on=sum(p[-1][0] - p[0][0] for p in runs(spts, 0 * c)) / ell,
               rest2=(sum(p[4] for p in pl) + square(kpts, 0)) / ell, s=area(spts, 0) / ell)
    return out


def best_gain(t, x):
    """largest mean of x^2 - y^2 over y with the same integral and |P| <= 1/2 at the nodes (a relaxation, so an upper estimate)"""
    t, x = np.asarray(t, float), np.asarray(x, float)
    h = np.diff(t)
    keep_ = h > 1e-12
    t = np.concatenate([[t[0]], t[1:][keep_]])
    x = np.concatenate([[x[0]], x[1:][keep_]])
    h = np.diff(t)
    n = len(h)
    mean = (x[1:] + x[:-1]) / 2
    w = np.sqrt(h)
    # y_i = mean_i - (P_{i+1} - P_i)/h_i with P_0 = P_n = 0
    Dm = diags([1.0 / h * w, -1.0 / h * w], [0, -1], shape=(n, n - 1)).toarray()
    sol = lsq_linear(Dm, mean * w, bounds=(-0.5, 0.5), method="bvls", max_iter=400)
    P = np.concatenate([[0.0], sol.x, [0.0]])
    y = mean - np.diff(P) / h
    return float((np.sum(h * (x[1:] ** 2 + x[1:] * x[:-1] + x[:-1] ** 2) / 3) - np.sum(h * y * y)) / (t[-1] - t[0]))


def facts(q, B, c, tol):
    """the elementary facts used in the written proof; returns the list of violated ones"""
    bad = []
    pl, ell = q["plats"], q["ell"]
    assigned = [p for p in pl if p[5] > 0]
    if any(p[3] < B * B - tol for p in assigned):
        bad.append("an assigned plateau removes less than B^2")
    if any((p[1] - p[0]) ** 2 < 4 * p[3] - tol for p in assigned):
        bad.append("an assigned plateau is shorter than 2 sqrt(A)")
    if any(p[5] > p[2] + tol for p in pl):
        bad.append("assigned measure above the plateau height")
    if len(assigned) * B * B > ell * q["j"] + tol:
        bad.append("more assigned plateaus than removed area / B^2")
    # total variation of r_s, computed from r_s itself
    levels = []
    for a, b in q["spts"]:
        p = next((p for p in pl if p[0] < a < p[1]), None)
        levels.append((a, p[2] if p else b))
    for p in pl:
        levels += [(p[0], p[2]), (p[1], p[2])]
    levels.sort(key=lambda v: v[0])
    var = sum(abs(b[1] - a[1]) for a, b in zip(levels, levels[1:]))
    if abs(var - 2 * ell * q["d"]) > tol * 100:
        bad.append("variation of r_s is not twice the assigned measure")
    if any(abs(b[1] - a[1]) > b[0] - a[0] + tol for a, b in zip(levels, levels[1:])):
        bad.append("r_s is not 1-Lipschitz")
    if q["on"] < 2 * q["j"] / B + 2 * q["d"] - tol:
        bad.append("time with s > 0 below 2j/B + 2d")
    if ell * q["s"] < ell * (q["j"] + 2 * B * q["d"]) + sum(p[5] ** 2 for p in pl) - tol:
        bad.append("mass of s below j + 2Bd + sum of squares")
    if q["rest2"] > 2 * B / 3 * q["j"] + c * q["k"] + tol:
        bad.append("square of x - r above (2B/3) j + c k")
    return bad


def slacks(q, e, B, c):
    j, d, k, mu = q["j"], q["d"], q["k"], q["mu"]
    dd = d * d / j if j > 0 else 0 * d
    return (mu - (j + 2 * B * d + B * B * dd + c - k), c * (1 - 2 * j / B - 2 * d) - k, 2 * B / 3 * j + 2 * d + c * k - (j - k) ** 2 - e)


# ------------------------------------------------------------------ cycles
def lipschitz(x, h):
    """largest nonnegative h-Lipschitz function below x with zero ends"""
    x = np.maximum(np.asarray(x, float), 0)
    x[0] = x[-1] = 0
    for i in range(1, len(x)):
        x[i] = min(x[i], x[i - 1] + h)
    for i in range(len(x) - 2, -1, -1):
        x[i] = min(x[i], x[i + 1] + h)
    return x


def random_profile(n, h):
    kind = rng.integers(3)
    if kind == 0:
        x = np.cumsum(rng.choice([-1, 0, 1], n + 1, p=[0.45, 0.1, 0.45])) * h
        x = x - x.min() * rng.random()
    elif kind == 1:
        x = np.zeros(n + 1)
        for _ in range(rng.integers(1, 6)):
            top, at, flat = rng.uniform(0.1, 2.5), rng.integers(0, n), rng.integers(0, n // 3)
            x = np.maximum(x, top - h * np.maximum(np.abs(np.arange(n + 1) - at) - flat, 0))
    else:
        x = np.abs(np.cumsum(rng.uniform(-1, 1, n + 1))) * h
    return lipschitz(x, h)


def evaluate(x, h, B, c, with_gain):
    t = list(np.arange(len(x)) * h)
    q = quantities(t, list(map(float, x)), B, c, np.sqrt)
    e = best_gain(t, x) if with_gain else 0.0
    return q, e, slacks(q, e, B, c)


print("1. Random cycles: the elementary facts of the proof and the three inequalities")
low, count, violated, cycles = [9.0, 9.0, 9.0], 0, [], []
for trial in range(600):
    n, h = int(rng.integers(20, 90)), float(rng.choice([0.05, 0.1, 0.15]))
    x = random_profile(n, h)
    if x.max() <= 0:
        continue
    B, c = float(rng.uniform(0.3, 1.6)), float(rng.choice([0.0, 0.05, 0.1, 0.3, 0.6]))
    q, e, sl = evaluate(x, h, B, c, True)
    violated += facts(q, B, c, 1e-9)
    low = [min(a, b) for a, b in zip(low, sl)]
    count += 1
    cycles.append((x, h, B, c, e))
check("%d cycles: every elementary fact holds" % count, not violated, "violations: %s" % sorted(set(violated)) if violated else "")
check("(I1), (I2), (I3) hold on all of them", min(low) > -1e-9, "least slacks %.2e, %.2e, %.2e" % tuple(low))

print("2. A search for cycles that make each inequality tight, with the B and c of the page and d >= 0.02")
Bp, cp = 1.04463, 0.048548
best = {}
for which in (0, 1, 2):
    record = None
    for start in range(6):
        n, h = 80, 0.1
        x = random_profile(n, h)
        if which == 2 and x.max() < 0.8:
            x = lipschitz(x + 0.8, h)
        q, e, sl = evaluate(x, h, Bp, cp, which == 2)
        scale = max(e, 0.02) if which == 2 else max(q["mu"], 0.02)
        value, temp = sl[which] / scale, 0.05
        for it in range(700 if which == 2 else 2500):
            y = x.copy()
            at, wid, amp = rng.integers(1, n), rng.integers(1, 14), rng.normal() * h * 3
            y += amp * np.maximum(1 - np.abs(np.arange(n + 1) - at) / wid, 0)
            y = lipschitz(y, h)
            if y.max() < 0.2:
                continue
            q, e, sl = evaluate(y, h, Bp, cp, which == 2)
            if q["j"] <= 0 or q["d"] < 0.02 or (which == 2 and e < 0.02):
                continue
            scale = max(e, 0.02) if which == 2 else max(q["mu"], 0.02)
            v = sl[which] / scale
            if v < value or rng.random() < np.exp(-(v - value) / temp):
                x, value = y, v
            if record is None or v < record[0]:
                record = (v, y.copy(), h, e)
            temp *= 0.995
    best[which] = record
names = ("(I1)", "(I2)", "(I3)")
for which, (v, x, h, e) in best.items():
    q = quantities([mp.mpf(i) / 10 for i in range(len(x))], [mp.mpf(repr(float(v_))) if v_ > 0 else mp.mpf(0) for v_ in x], mp.mpf("1.04463"), mp.mpf("0.048548"), mp.sqrt)
    sl = slacks(q, mp.mpf(e), mp.mpf("1.04463"), mp.mpf("0.048548"))
    check("%s holds on the worst cycle found; recomputed with 50 digits" % names[which], sl[which] > -mp.mpf(10) ** -12 and not facts(q, mp.mpf("1.04463"), mp.mpf("0.048548"), mp.mpf(10) ** -12),
          "relative slack %.3e, slack %s, j = %.4f, d = %.4f, k = %.4f, mu = %.4f" % (v, mp.nstr(sl[which], 4), *(float(q[z]) for z in ("j", "d", "k", "mu"))))

print("3. The combined linear bound of the page on the same cycles")
u = 0.04367811
lam = (1 - cp * (cp + 2 * u)) / (Bp + cp + Bp * Bp * 0.39996)
least = 9.0
for x, h, B, c, e in cycles:
    q = quantities(list(np.arange(len(x)) * h), list(map(float, x)), Bp, cp, np.sqrt)
    least = min(least, lam * q["mu"] + (cp + u) ** 2 - e)
check("e <= lambda mu + (c+u)^2 on all random cycles", least > 0, "least slack %.2e; the exact frontier predicts at least %.2e" % (least, 0.0085057 - 0.0082500))

print("4. Controls: altered inequalities must break on these cycles")


def survives(alter):
    for x, h, B, c, e in cycles:
        q = quantities(list(np.arange(len(x)) * h), list(map(float, x)), B, c, np.sqrt)
        if alter(q, e, B, c) < -1e-9:
            return False
    return True


must_fail("(I1) with 3Bd in place of 2Bd", survives(lambda q, e, B, c: slacks(q, e, B, c)[0] - B * q["d"]))
must_fail("(I2) with 3d in place of 2d", survives(lambda q, e, B, c: slacks(q, e, B, c)[1] - c * q["d"]))
must_fail("(I3) with (B/3) j in place of (2B/3) j", survives(lambda q, e, B, c: slacks(q, e, B, c)[2] - B / 3 * q["j"]))
must_fail("(I3) with d in place of 2d", survives(lambda q, e, B, c: slacks(q, e, B, c)[2] - q["d"]))
print("RESULT: " + ("FAILED" if FAILED else "as stated"))
sys.exit(1 if FAILED else 0)
