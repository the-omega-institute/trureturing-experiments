"""The triples with a law over F_p that contain two labels of one class
(note, table of section 7.2, last column counts distinct classes only).
Exact ranks mod p, all class pairs (a, b), all 16 choices of representatives.
Usage: repeated_laws.py p"""
import sys, time
from itertools import product
from collections import Counter
from tk import *
p = int(sys.argv[1])
sq = {x * x % p for x in range(1, p)}
inv = [0] + [pow(a, -1, p) for a in range(1, p)]


def rp(q):
    q = [t % p for t in q]
    f = inv[next(t for t in q if t)]
    return tuple(t * f % p for t in q)


def rpc(q):
    return min(rp(q), rp(conj(q)))


rays = {rp(q) for q in product(range(p), repeat=4)
        if any(q) and next(t for t in q if t) == 1 and sum(t * t for t in q) % p in sq}
cls = {}
for q in sorted(rays):
    cls.setdefault(min(rp(qmul(q, k)) for k in K4), q)
C = sorted(cls)
orb = {}
reps = []
size = Counter()
for q in C:
    if q not in orb:
        for o in O24:
            orb.setdefault(min(rp(qmul(qmul(qmul(o, q), conj(o)), k)) for k in K4), len(reps))
        reps.append(q)
    size[orb[q]] += 1
TC = sorted({rpc(t) for t in T12})
OC = {min(rp(qmul(o, k)) for k in K4) for o in O24 if rpc(o) not in TC}
E = {}


def e(r):
    if r not in E:
        E[r] = [t % p for t in ev(r)]
    return E[r]


LA = {c: {rpc(qmul(c, conj(u))) for u in U8} for c in C}
H = [t % p for t in H192]


def law(sets, labs):
    s = set().union(*sets)
    for i in range(len(labs)):
        for j in range(i):
            s.add(rpc(qmul(labs[i], conj(labs[j]))))
    rows = [e(r) for r in sorted(s | set(TC))]
    r1 = flint.nmod_mat(rows, p).rank()
    return flint.nmod_mat(rows + [H], p).rank() == r1


t0 = time.time()
n = Counter()
kinds = Counter()
for i, a in enumerate(reps):
    if a in TC or rpc(a) in TC:
        continue
    for k1 in K4:
        for k2 in K4:
            if law([LA[a]], [a, qmul(a, k1), qmul(a, k2)]):
                n['aaa'] += size[i]
    for b in C:
        if b == a or rpc(b) in TC:
            continue
        for k1 in K4:
            for k2 in K4:
                if law([LA[a], LA[b]], [a, qmul(a, k1), qmul(b, k2)]):
                    n['aab'] += 3 * size[i]
                    kinds[a in OC, b in OC] += 3 * size[i]
print(f"p={p}: classes {len(C)}, orbits {len(reps)}, octahedral classes among them "
      f"{len(OC & set(C))}; ordered triples with a law and a repeated class: {dict(n)}, "
      f"(first, second class octahedral): {dict(kinds)}  {time.time()-t0:.0f}s")
tot = sum(n.values())
want = 288 if p % 8 in (1, 7) else 0
print("RESULT:", "as stated" if tot == want and all(k == (True, True) for k in kinds) else "FAILED")
