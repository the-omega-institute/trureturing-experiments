"""Second own census for odd denominator parts n <= NMAX (default 5),
Python + flint, exact.  For every class triple (first class = representative of
the lowest orbit) and all 16 choices of representatives in K:
  rank modulo P = 1073741789 of the merged address columns with T and Haar;
  full rank mod P  => independent over Q => no law;
  otherwise ranks over Q decide.
The relations are extracted with the pivot convention 'T first, then rays in
lexicographic order' and looked up in the published census_circuits.txt."""
import ast, os, sys, time
from collections import Counter
from itertools import combinations
from math import isqrt
from tk import *

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 5
P = 1073741789
rays = {}
for n in range(3, NMAX + 1, 2):
    for N in (n * n, 4 * n * n):
        R = isqrt(N)
        for a in range(0, R + 1):
            for b in range(-R, R + 1):
                for c in range(-R, R + 1):
                    r = N - a * a - b * b - c * c
                    if r < 0:
                        continue
                    d = isqrt(r)
                    if d * d != r:
                        continue
                    for e in {d, -d}:
                        q = (a, b, c, e)
                        if gcd(gcd(a, b), gcd(c, e)) == 1 and ray(q) == q:
                            rays[q] = n
cl = {}
for q in rays:
    cl.setdefault(min(ray(qmul(q, k)) for k in K4), rays[q])
order = sorted(cl, key=lambda q: (cl[q], q))
orb = {}
reps = []
for q in order:
    if q in orb:
        continue
    for o in O24:
        orb.setdefault(min(ray(qmul(qmul(qmul(o, q), conj(o)), k)) for k in K4),
                       len(reps))
    reps.append(q)
TC = sorted({rayc(t) for t in T12})
TS = set(TC)
LA = {q: sorted({rayc(qmul(q, conj(u))) for u in U8}) for q in order}
EV = {}


def e(r):
    v = EV.get(r)
    if v is None:
        v = EV[r] = ev(r)
    return v


pub = set()
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'census_circuits.txt')):
    pub.add(tuple(tuple(r) for r in ast.literal_eval(line.split(' ', 1)[1])))
assert len(pub) == 3227
st = Counter()
mine = set()
laws = []
t0 = time.time()


def treat(labels, sets, tag):
    s = set()
    for t in sets:
        s.update(t)
    for a, b in combinations(labels, 2):
        s.add(rayc(qmul(a, conj(b))))
    s -= TS
    rs = TC + sorted(s)
    rows = [e(r) for r in rs]
    k = len(rows)
    if flint.nmod_mat(k + 1, 50, [x for r in rows for x in r] + H192, P).rank() == k + 1:
        st[tag, 'independent', 'merged' if len(s) < 27 else '27'] += 1
        return
    r1 = rankZ(rows)
    r2 = rankZ(rows + [H192])
    if r1 == r2:
        st[tag, 'law'] += 1
        laws.append(labels)
    else:
        st[tag, 'dependent, no law'] += 1
    M = flint.nmod_mat([[x % P for x in r] for r in rows], P).transpose()
    R, rk = M.rref()
    assert rk == r1                      # rank mod P = rank over Q
    piv = []
    c = 0
    for i in range(rk):
        while int(R[i, c]) == 0:
            c += 1
        piv.append(c)
        c += 1
    for f in range(k):
        if f in piv:
            continue
        S = [rs[f]] + [rs[p] for i, p in enumerate(piv) if int(R[i, f])]
        mine.add(tuple(sorted(S)))


for i, r in enumerate(reps):
    lst = [q for q in order if orb[q] >= i and q != r]
    for a, h in enumerate(lst):
        for t in lst[a + 1:]:
            for k1 in K4:
                hk = qmul(h, k1)
                for k2 in K4:
                    treat([r, hk, qmul(t, k2)], (LA[r], LA[h], LA[t]), 'distinct')
    # two labels of one class, one of another; three of one class; K labels
    prs = list(combinations(K4, 2))
    treat([r, qmul(r, K4[1]), qmul(r, K4[2])], (LA[r],), 'repeated')
    for a, b in prs:
        treat([a, b, r], (LA[r],), 'K')
        treat([ONE, qmul(r, a), qmul(r, b)], (LA[r],), 'K')
    for h in order:
        if h != r:
            for a, b in prs:
                treat([qmul(r, a), qmul(r, b), h], (LA[r], LA[h]), 'repeated')
            if orb[h] >= i:
                for a in K4:
                    for b in K4:
                        treat([ONE, qmul(r, a), qmul(h, b)], (LA[r], LA[h]), 'K')
    print(f"orbit {i} rep {r} {time.time()-t0:.0f}s", file=sys.stderr, flush=True)
print("classes", len(order), "orbits", len(reps))
for k, v in sorted(st.items()):
    print("  ", *k, v)
print("laws", len(laws))
print("supports of relations", len(mine), "sizes",
      dict(sorted(Counter(len(s) for s in mine).items())),
      "of which in census_circuits.txt:", len(mine & pub))
print("RESULT:", "as stated" if not laws and mine <= pub else "CHECK")
