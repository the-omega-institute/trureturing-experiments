"""Classes with odd denominator part <= 13, orbits, number of triples in
the convention 'first label = orbit representative', and the coaxial family in
that range, enumerated directly and compared with census_laws.txt; plus the
published circuits re-checked over Q with my own toolkit."""
import ast, os
from collections import Counter
from itertools import combinations
from math import isqrt
from tk import *

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra, flush=True)


# ---- unit rays with odd denominator part n: |q|^2 = n^2 or 4 n^2
rays = {}
for n in range(3, 14, 2):
    for N in (n * n, 4 * n * n):
        R = isqrt(N)
        for a in range(0, R + 1):
            for b in range(-isqrt(N - a * a), isqrt(N - a * a) + 1):
                m = N - a * a - b * b
                for c in range(-isqrt(m), isqrt(m) + 1):
                    d2 = m - c * c
                    d = isqrt(d2)
                    if d * d != d2:
                        continue
                    for e in {d, -d}:
                        q = (a, b, c, e)
                        g = 0
                        for t in q:
                            g = gcd(g, t)
                        if g == 1 and ray(q) == q:
                            rays[q] = n
say("6240 rays", len(rays) == 6240, len(rays))
cl = {}
for q in rays:
    cl.setdefault(min(ray(qmul(q, k)) for k in K4), rays[q])
order = sorted(cl, key=lambda q: (cl[q], q))
say("1560 classes 36,90,168,324,396,546",
    [sum(1 for q in order if cl[q] == n) for n in range(3, 14, 2)]
    == [36, 90, 168, 324, 396, 546])
orb = {}
reps = []
for q in order:
    if q in orb:
        continue
    for o in O24:
        orb.setdefault(min(ray(qmul(qmul(qmul(o, q), conj(o)), k)) for k in K4),
                       len(reps))
    reps.append(q)
say("73 orbits", len(reps) == 73 and len(orb) == 1560)
tot = 0
rec = 0
for i, r in enumerate(reps):
    N = sum(1 for q in order if orb[q] >= i) - 1
    tot += N * (N - 1) // 2 * 16
print("     class triples (first = orbit representative) x 16:", tot,
      f"= {tot:.3e}")
# ordered triples of classes x 16 that this represents
print("     all unordered triples of distinct rays:", 6240 * 6239 * 6238 // 6)


def coax(q):
    """(n, m, tan(phi/2) modulo phi -> phi+180) if q = g_n(phi) h^(n-m) kappa, not in O"""
    for n_ in range(3):
        for e in range(3):
            for k in K4:
                v = qmul(qmul(q, conj(k)), conj(hpow(e)))
                if all(v[i + 1] == 0 for i in range(3) if i != n_):
                    a, b = v[0], v[n_ + 1]
                    if a == 0 or b == 0 or abs(a) == abs(b):
                        return None
                    t = Fr(b, a)
                    return n_, (n_ - e) % 3, max(t, -1 / t)
    return None


ax = {q: coax(q) for q in order}
A = [q for q in order if ax[q]]
print("     classes on the 18 circles:", len(A), Counter(cl[q] for q in A))
pred = set()
for i, r in enumerate(reps):
    if not ax[r]:
        continue
    for a, b in combinations([q for q in A if orb[q] >= i and q != r], 2):
        t = (ax[r], ax[a], ax[b])
        if len({s[0] for s in t}) == 1 and len({s[1] for s in t}) == 3 \
           and len({s[2] for s in t}) == 3:
            for k1 in K4:
                for k2 in K4:
                    pred.add((r, frozenset((ray(qmul(a, k1)), ray(qmul(b, k2))))))
laws = []
for line in open(os.path.join(DATA, 'census_laws.txt')):
    laws.append([tuple(r) for r in
                 ast.literal_eval(line[line.index('[['):line.index(']]') + 2])])
L = {(t[0], frozenset(t[1:])) for t in laws}
say("census_laws.txt = the coaxial family in range (one left axis, three right "
    "axes, angles distinct mod 180), first label the orbit representative",
    len(laws) == 160 and L == pred, f"{len(laws)} lines, {len(pred)} predicted")
say("no label with e out of {0,1,2} pairwise distinct or repeated angle", all(
    len({coax(q)[1] for q in t}) == 3 and len({coax(q)[2] for q in t}) == 3
    and len({coax(q)[0] for q in t}) == 1 for t in laws))
print("     denominators (odd part):",
      Counter(tuple(sorted(rays[ray(q)] for q in t)) for t in laws))
TC = sorted({rayc(t) for t in T12})


def law(labels):
    s = {rayc(qmul(y, conj(u))) for y in labels for u in U8}
    s |= {rayc(qmul(a, conj(b))) for a, b in combinations(labels, 2)}
    rows = [ev(r) for r in TC + sorted(s - set(TC))]
    return rankZ(rows) == rankZ(rows + [H192])


say("each of the 160 has a signed law over Q", all(law(t) for t in laws))
# control: coaxial triples with two equal angles or two equal right axes: none
import random
rnd = random.Random(7)
cnt = 0
bad = 0
B = [t for t in combinations(A, 3) if len({ax[q][0] for q in t}) == 1
     and not (len({ax[q][1] for q in t}) == 3 and len({ax[q][2] for q in t}) == 3)]
for t in rnd.sample(B, min(1500, len(B))):
    cnt += 1
    bad += law([qmul(q, rnd.choice(K4)) for q in t])
say("control: coaxial triples in range with a repeated right axis or angle "
    "have no law", bad == 0, f"{cnt} of {len(B)}")
# ---- the published circuits
n = bad = 0
sz = Counter()
for line in open(os.path.join(DATA, 'census_circuits.txt')):
    S = [tuple(r) for r in ast.literal_eval(line.split(' ', 1)[1])]
    n += 1
    sz[len(S)] += 1
    if rankZ([ev(r) for r in S]) != len(S) - 1:
        bad += 1
say("3227 published supports, each of rank one less than its size over Q",
    n == 3227 and bad == 0, dict(sorted(sz.items())))
print("RESULT:", "as stated" if ok else "FAILED")
