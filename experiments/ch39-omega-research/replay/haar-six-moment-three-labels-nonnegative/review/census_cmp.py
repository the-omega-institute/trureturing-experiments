"""Exact part of my census and comparison with census_laws.txt.
usage: census_cmp.py NMAX DIR      (DIR = outdir of "cens Q NMAX threads outdir")"""
import ast, os, sys
from collections import Counter
from itertools import combinations
from tk import *

NMAX = int(sys.argv[1])
DIR = sys.argv[2]
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra, flush=True)


TC = sorted({rayc(t) for t in T12})


def addr(labels):
    s = set()
    for y in labels:
        for u in U8:
            s.add(rayc(qmul(y, conj(u))))
    for a, b in combinations(labels, 2):
        s.add(rayc(qmul(a, conj(b))))
    return sorted(s - set(TC))


def has_law(labels):
    rows = [ev(r) for r in TC + addr(labels)]
    r1 = rankZ(rows)
    r2 = rankZ(rows + [H192])
    return r1 == r2, len(rows), r1


def canon(tr):
    best = None
    for o in O24:
        co = conj(o)
        im = [qmul(qmul(o, y), co) for y in tr]
        for k in K4:
            t = tuple(sorted(ray(qmul(v, k)) for v in im))
            if best is None or t < best:
                best = t
    return best


# ---- the circuits
n = bad = 0
sizes = Counter()
for line in open(f'{DIR}/circuits_{NMAX}.txt'):
    S = [tuple(r) for r in ast.literal_eval(line)]
    n += 1
    rows = [ev(r) for r in TC + S]
    rk = rankZ(rows)
    sizes[len(S), len(rows) - rk] += 1
    if rk >= len(rows):
        bad += 1
say(f"{n} circuits modulo 2^31-1 are all dependent over Q (with the 8 T "
    "columns)", bad == 0 and n > 0, f"bad {bad}, (size, corank): {dict(sizes)}")

# ---- laws
mine = []
kl = 0
for line in open(f'{DIR}/laws_{NMAX}.txt'):
    if line.startswith('K'):
        kl += 1
        continue
    i = line.rindex(']')
    mine.append([tuple(r) for r in ast.literal_eval(line[:i + 1])])
say("no law with a label in K", kl == 0, kl)


def odd_part(q):
    r = int(nrm(q) ** .5 + .5)
    assert r * r == nrm(q)
    while r % 2 == 0:
        r //= 2
    return r


theirs = []
for line in open(os.path.join(DATA, 'census_laws.txt')):
    t = [tuple(r) for r in ast.literal_eval(line[line.index('[['):line.index(']]') + 2])]
    if max(odd_part(q) for q in t) <= NMAX:
        theirs.append(t)
print("records with a law: mine", len(mine), " theirs in this range", len(theirs))
A = {(t[0], frozenset(t[1:])) for t in mine}
B = {(t[0], frozenset(t[1:])) for t in theirs}
print("identical as records (first label, unordered pair):", A == B,
      len(A), len(B), len(A & B))
ca = {canon(t) for t in mine}
cb = {canon(t) for t in theirs}
say("same triples up to conjugation by O and right multiplication by K",
    ca == cb, f"{len(ca)} {len(cb)}")
say("each has a signed law over Q (exact rank)",
    all(has_law(t)[0] for t in mine) and all(has_law(t)[0] for t in theirs))


# ---- the coaxial family in range, enumerated directly
def coax(q):
    """(n, m, tan(phi/2) up to phi+180) if q = g_n(phi) h^(n-m) kappa"""
    for n_ in range(3):
        for e in range(3):
            for k in K4:
                v = qmul(qmul(q, conj(k)), conj(hpow(e)))
                if all(v[i + 1] == 0 for i in range(3) if i != n_):
                    a, b = v[0], v[n_ + 1]
                    if a == 0 or b == 0 or abs(a) == abs(b):
                        return None            # in O
                    t = Fr(b, a)
                    return n_, (n_ - e) % 3, max(t, -1 / t)
    return None


classes = []
for line in open(f'{DIR}/classes_{NMAX}.txt'):
    a, rest = line.split(' ', 1)
    q, orb = rest.split(' orbit ')
    classes.append((tuple(ast.literal_eval(q)), int(orb)))
ax = [coax(q) for q, _ in classes]
idx = [i for i, t in enumerate(ax) if t]
rep = {}
for i, (_, o) in enumerate(classes):
    rep.setdefault(o, i)
cnt_records = 0
pred = set()
for o, r in rep.items():
    if not ax[r]:
        continue
    L = [i for i in idx if classes[i][1] >= o]
    for a, b in combinations(L, 2):
        t = (ax[r], ax[a], ax[b])
        if len({s[0] for s in t}) == 1 and len({s[1] for s in t}) == 3 \
           and len({s[2] for s in t}) == 3:
            for k1 in K4:
                for k2 in K4:
                    cnt_records += 1
                    pred.add(canon([classes[r][0], qmul(classes[a][0], k1),
                                    qmul(classes[b][0], k2)]))
say("coaxial triples in range (one left axis, three right axes, angles "
    "distinct mod 180), first label an orbit representative, times 16",
    cnt_records == len(mine) and pred == ca,
    f"records {cnt_records}, up to symmetry {len(pred)}")
say("all laws are coaxial", ca <= pred)
print("classes on the 18 circles:", len(idx), "of", len(classes))
print("RESULT:", "as stated" if ok else "FAILED")
