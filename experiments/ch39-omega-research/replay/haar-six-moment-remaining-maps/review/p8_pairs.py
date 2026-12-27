"""Second reading, section 6 of the note: the 48 pairs.  usage: python3 p8_pairs.py ../pairs48.txt
Compares the file of the census with: pairs from two different cosets, pairs decided directly (exact ranks), pairs produced by the
twelve involutions, by the maps of order three, by the maps of order four.  Also the classes of the five involution representatives."""
import sys
from collections import Counter
from flint import fmpz_mat
from q195 import *

ok = True


def check(label, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', label, extra, flush=True)


H = [haar192(m) for m in MONO6]


def monos(q):
    P = [[1, x, x*x, x**3, x**4, x**5, x**6] for x in q]
    return [P[0][m[0]]*P[1][m[1]]*P[2][m[2]]*P[3][m[3]] for m in MONO6]


def law(labels):
    M = [monos(q) for q in sorted({ray(mul(x, conj(y))) for x in labels for y in labels})]
    return fmpz_mat(M).rank() == fmpz_mat(M + [H]).rank()


def coset(g):
    return frozenset(ray(mul(g, w)) for w in V)


def order(A):
    n, B = 1, A
    while B != ID:
        B = lin_ray(lin_mul(B, A))
        n += 1
    return n


filep = set()
for line in open(sys.argv[1], encoding='utf-8'):
    if line.strip() and line[0] != '#':
        x, y = line.split('|')
        filep.add(frozenset((ray(tuple(map(int, x.split()))), ray(tuple(map(int, y.split()))))))
W = sorted(Wset)
diff = {frozenset((g, h)) for g in W for h in W if coset(g) != coset(h)}
same = {frozenset((g, h)) for g in W for h in W if g != h and coset(g) == coset(h)}
check('66 pairs of rays of W = 48 in different cosets + 18 in one coset', len(diff) == 48 and len(same) == 18)
check('the file pairs48.txt lists exactly the 48 pairs from two different cosets', filep == diff, len(filep))
check('direct exact decision: all 48 have a law, none of the 18 has', all(law(U + list(p)) for p in diff) and not any(law(U + list(p)) for p in same))
prod = {}
for o, v in ALLMAPS:
    A = map_lin(o, v)
    n = order(A)
    key = n if n != 2 else ('2, o in V' if o in Vset else '2, o in W')
    for g in W:
        h = ray(lin_apply(A, g))
        if coset(g) != coset(h):
            prod.setdefault(key, set()).add(frozenset((g, h)))
            if key == '2, o in W':
                assert g in {ray(mul(o, u)) for u in U}
print('pairs produced, by type of map:', {k: len(x) for k, x in prod.items()})
check('involutions with o in W, order three, order four: each family gives all 48 pairs; o in V gives none', all(prod.get(k) == diff for k in ('2, o in W', 3, 4)) and '2, o in V' not in prod)

# five classes of involutions
G = {map_lin(o, v): (o, v) for o, v in ALLMAPS}
inv = {A: next(B for B in G if lin_ray(lin_mul(A, B)) == ID) for A in G}
IN = {'I1': (K, ONE), 'I2': (I, K), 'I3': (K, K), 'I4': ((0, 1, 1, 0), ONE), 'I5': (ONE, K)}
cl = {n: {lin_ray(lin_mul(lin_mul(M, map_lin(*x)), inv[M])) for M in G} for n, x in IN.items()}
check('classes of I1..I5 have sizes 3, 6, 3, 12, 3, are disjoint and exhaust the 27 involutions', [len(cl[n]) for n in ('I1', 'I2', 'I3', 'I4', 'I5')] == [3, 6, 3, 12, 3] and set().union(*cl.values()) == {A for A in G if order(A) == 2} and sum(map(len, cl.values())) == 27)
g = (3, 5, 7, 11)
check('I2 is h = i g conj(i) k, I3 is the ray k g, I5 is g k', ray(lin_apply(map_lin(I, K), g)) == ray(mul(mul(mul(I, g), conj(I)), K)) and ray(lin_apply(map_lin(K, K), g)) == ray(mul(K, g)) and ray(lin_apply(map_lin(ONE, K), g)) == ray(mul(g, K)))
fif = {map_lin(o, v) for o in Vset for v in V} - {ID}
check('the fifteen maps v1 g v2 are the involutions with o in V: classes I1, I2, I3, I5', fif == cl['I1'] | cl['I2'] | cl['I3'] | cl['I5'] and len(fif) == 15)
check('the twelve maps e g conj(e) u form the class I4', cl['I4'] == {map_lin(o, v) for o in Wset if o[0] == 0 for v in V if v == ONE or sum(a*b for a, b in zip(o, v)) == 0})
check('group orders |Gamma| for I1..I5', [len(gamma_group(map_lin(*IN[n]))) for n in IN] == [64, 32, 64, 16, 32])
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
