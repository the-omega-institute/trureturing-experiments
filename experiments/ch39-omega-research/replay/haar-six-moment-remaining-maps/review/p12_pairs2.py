"""Second reading: all unordered pairs {g, h} of integer rays with |coord| <= BOUND outside the twelve Hurwitz rays, no relation between g and h.
Own exact rank test (rows q^m of the 46 address classes).  Compares the pairs with a law with the 48 pairs from different cosets of W.
A finite census, consistency only.  usage: python3 p12_pairs2.py BOUND [first last]"""
import sys, time
from flint import fmpz_mat
from q195 import *

H = [haar192(m) for m in MONO6]
t0 = time.time()
BD = int(sys.argv[1])


def monos(q):
    P = [[1, x, x*x, x**3, x**4, x**5, x**6] for x in q]
    return [P[0][m[0]]*P[1][m[1]]*P[2][m[2]]*P[3][m[3]] for m in MONO6]


# averaging a law over (x, y) -> (y, x) shows that forms even in q0 suffice: 50 equations, one address of each conjugate pair
EV = [i for i, m in enumerate(MONO6) if m[0] % 2 == 0]
ev = lambda q: [t for i, t in enumerate(monos(q)) if MONO6[i][0] % 2 == 0]
HE = [H[i] for i in EV]
TT = [ev(t) for t in sorted(Tset)]
R = [r for r in sorted({ray(p) for p in product(range(-BD, BD + 1), repeat=4) if any(p)}) if r not in Tset]
half = {g: [ev(mul(g, conj(c))) for c in U] for g in R}
found, n = set(), 0
lo = int(sys.argv[2]) if len(sys.argv) > 2 else 0
hi = min(int(sys.argv[3]), len(R)) if len(sys.argv) > 3 else len(R)
for a in range(lo, hi):
    base = TT + half[R[a]]
    for b in range(a + 1, len(R)):
        M = base + half[R[b]] + [ev(mul(R[a], conj(R[b])))]
        n += 1
        if fmpz_mat(M).rank() == fmpz_mat(M + [HE]).rank():
            found.add(frozenset((R[a], R[b])))
coset = lambda g: frozenset(ray(mul(g, w)) for w in V)
idx = {r: i for i, r in enumerate(R)}
want = {frozenset((g, h)) for g in Wset for h in Wset if coset(g) != coset(h) and lo <= min(idx[g], idx[h]) < hi}
ok = found == want and (len(want) == 48 or (lo, hi) != (0, len(R)))
print('bound', BD, 'rays', len(R), 'first index', lo, 'to', hi, 'pairs', n, 'with a law', len(found), 'equal to the expected pairs in this range:', len(want), found == want, 'even forms', len(EV), 'secs', int(time.time() - t0))
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
