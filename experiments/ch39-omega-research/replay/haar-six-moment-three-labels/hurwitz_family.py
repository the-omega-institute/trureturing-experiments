"""The label 1, i, j or k together with two labels of the family g h^e (g a rotation about the i axis): exact test.
The denominators here go beyond the census of hurwitz_triples.py.  Seven rotations g (the ones of coset_family.py),
all exponents e, e' in {0, 1, 2}, the third label on each of the four lines 1, i, j, k.  A pair with the same g needs
e != e'.  Labels that fall on one of the twelve Hurwitz lines do not occur (a b != 0 for every g).
Only the definitions of triples.py are used (law: exact rank comparison over Q).
usage: python3 hurwitz_family.py"""
import sys
from itertools import combinations, product
from triples import OLD, law, addresses, mul, conj, ray, OLDADDR

H = (1, 1, 1, 1)
def hpow(m):
    r = (1, 0, 0, 0)
    for _ in range(m % 3): r = mul(r, H)
    return r
G = [(4, 3, 0, 0), (4, -3, 0, 0), (12, 5, 0, 0), (12, -5, 0, 0), (15, 8, 0, 0), (7, 24, 0, 0), (-3, 4, 0, 0)]
K = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
ok = True
f, n, r = law(OLDADDR); print('eight old labels alone: law', f); ok &= (not f)
e = (0, 1, 1, 0); g0 = mul(e, OLD[0]); h0 = mul(mul(e, g0), conj(e))
f2 = law(addresses(OLD + [g0, h0, K[0]]))[0]; print('octahedral pair with the label 1: law', f2); ok &= f2
# the three-label example of the note has a law; with its third label replaced by 1 the test below must decide
ex = [ray(mul((12, 5, 0, 0), hpow(0))), ray(mul((4, 3, 0, 0), hpow(1))), ray(mul((4, -3, 0, 0), hpow(2)))]
f3, n3, r3 = law(addresses(OLD + ex)); print('example of the note', ex, ': law', f3, '| lines', n3, '| rank', r3); ok &= f3 and n3 == 58 and r3 == 56
tested = 0; found = []; minl = 99; maxl = 0
for (a, b) in list(combinations(range(len(G)), 2)) + [(a, a) for a in range(len(G))]:
    for ea, eb in product(range(3), repeat=2):
        if a == b and ea >= eb: continue
        y = ray(mul(G[a], hpow(ea))); z = ray(mul(G[b], hpow(eb)))
        assert y != z and y not in OLDADDR and z not in OLDADDR
        for k in K:
            f, n, r = law(addresses(OLD + [k, y, z])); tested += 1
            minl = min(minl, n); maxl = max(maxl, n)
            if f: found.append((k, y, z, n, r)); print('LAW FOUND:', k, y, z, '| lines', n, '| rank', r, flush=True)
print('label sets tested:', tested, '| with a law:', len(found), '| address lines between', minl, 'and', maxl)
print('RESULT:', 'controls as expected' if ok else 'CONTROL FAILED', '| no law' if not found else '| %d laws' % len(found))
sys.exit(0 if ok else 1)
