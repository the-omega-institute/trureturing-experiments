"""The fifteen maps h = v1 g v2 (proposition 3 of the archived note) and all twelve maps, at irrational rays, with the full 84 equations over Q(sqrt D).
Expected: no law on the fifteen maps; on each of the twelve maps exactly the rays of e U."""
import sys, time, random
from r1_irrational import *
from r1_irrational import _old
import r1_irrational as rr
from q190 import V, I, J, K as KK, ONE, conj as qconj
def law(g, h):
    g, h = lift(g), lift(h); cols = dict(oldcols())
    pts = [q for x in (g, h) for y in UL for q in (qmul(x, conjq(y)), qmul(y, conjq(x)))] + [qmul(g, conjq(h)), qmul(h, conjq(g))]
    for q in pts:
        k = rkey(q)
        if k not in cols: cols[k] = column(q)
    L = list(cols.values()); D = Z2.D; A = [[c[i].x for c in L] + [D*c[i].y for c in L] for i in range(84)] + [[c[i].y for c in L] + [c[i].x for c in L] for i in range(84)]; rhs = [[b] for b in B6] + [[0]]*84
    return fmpz_mat(A).rank() == fmpz_mat([a + b for a, b in zip(A, rhs)]).rank()
EE = [(0, 1, 1, 0), (0, 1, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (0, 0, 1, 1), (0, 0, 1, -1)]
M15 = [(v1, v2) for v1 in V for v2 in V if (v1, v2) != (ONE, ONE)]; M12 = [(e, u) for e in EE for u in V if u == ONE or sum(x*y for x, y in zip(e, u)) == 0]
rnd = random.Random(15); ok = True
for D in (2, 3, 5):
    Z2.D = D; t0 = time.time(); w = Z2(0, 1); pts = [(1, w, w, w), (w, 1, 1, 1), (1, 1, 1, w), (Z2(1, 1), 1, 0, 0), (Z2(-1, 1), 1, 0, 0), (1, Z2(-1, 1), 0, 0), (1, w, 0, 0), (0, 1, w, 0), (1, 1, w, 0), (1, 1, 0, w), (w, w, 1, 0), (1, w, w, 0), (0, 1, 1, w), (w, 1, -1, 0), (1, Z2(1, 1), Z2(1, -1), 0)]
    pts += [tuple(Z2(rnd.randint(-2, 2), rnd.randint(-2, 2)) for _ in range(4)) for _ in range(12)]
    pts += [tuple(Z2(1, 1)*x for x in q) for q in ((1, 1, 0, 0), (0, 1, 1, 0), (0, 0, 1, -1), (1, 0, 0, 1), (1, 1, 1, 1))]        # controls: scaled octahedral rays
    n = f15 = f12 = bad = 0
    for g in pts:
        g = lift(g)
        if not any(g): continue
        for v1, v2 in M15: n += 1; r = law(g, qmul(qmul(lift(v1), g), lift(v2))); f15 += r; bad += r
        for e, u in M12:
            n += 1; r = law(g, qmul(qmul(qmul(lift(e), g), lift(qconj(e))), lift(u))); f12 += r; want = rkey(g) in {rkey(lift(qmul(e, c))) for c in U}; bad += r != want
    ok &= bad == 0; print('D = %d: %d rays, %d decisions; laws on the fifteen maps %d, on the twelve maps %d (all at rays of e U), mismatches %d   [%.0fs]' % (D, len(pts), n, f15, f12, bad, time.time() - t0)); sys.stdout.flush()
print('RESULT: as stated' if ok else 'RESULT: FAILED')
