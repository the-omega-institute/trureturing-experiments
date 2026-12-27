"""Direct check, added at archiving, of two statements about two added labels, with the exact law test of
../haar-six-moment-three-labels/triples.py (rank comparison over Q on all 84 sextic monomials, signed and asymmetric weights allowed).
 (1) one label on 1, i, j or k and the other label any nonzero real quaternion: no law;
 (2) both labels on the sixteen lines (R + R s) w, s = +-i+-j+-k, w in {1, i, j, k}: no law;
 (3) control: among the 66 pairs of norm-2 rays exactly 48 have a law.
Last line: RESULT: as stated / RESULT: FAILED"""
import os, sys, itertools, random, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'haar-six-moment-three-labels'))
from triples import OLD, law, addresses, rational_rays, mul, conj, ray, OLDADDR

ok = True; t0 = time.time()
V = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
HUR = {ray(p) for p in itertools.product((-1, 0, 1), repeat=4) if sum(x*x for x in p) in (1, 4)}
N2 = sorted({ray(p) for p in itertools.product((-1, 0, 1), repeat=4) if sum(x*x for x in p) == 2})
assert len(HUR) == 12 and len(N2) == 12
def has_law(g, h): return law(addresses(OLD + [g, h]))[0]
# (3) control
n = sum(has_law(g, h) for g, h in itertools.combinations(N2, 2))
print('(3) norm-2 pairs with a law:', n, 'of 66'); ok &= (n == 48)
# (1) label in V
R, _ = rational_rays(13)
random.seed(20261227)
ints = set()
while len(ints) < 3000:
    p = tuple(random.randint(-9, 9) for _ in range(4))
    if any(p) and ray(p) not in HUR: ints.add(ray(p))
pool = [('rational unit, denominator <= 13', R), ('random integer rays, coordinates up to 9', sorted(ints)), ('norm-2 rays', N2)]
for name, hs in pool:
    bad = 0; cnt = 0
    for h in hs:
        for v in (V if name == 'norm-2 rays' else V[:1] + [random.choice(V[1:])]):
            cnt += 1
            if has_law(v, h): bad += 1
    print('(1)', name, '| rays', len(hs), '| label sets', cnt, '| with a law', bad, '| %.0f s' % (time.time() - t0), flush=True); ok &= (bad == 0)
# (2) dg lines
S = [(0, 1, 1, 1), (0, 1, 1, -1), (0, 1, -1, 1), (0, -1, 1, 1)]
pts = []
for s in S:
    for w in V:
        for (a, b) in [(1, 2), (2, 1), (1, -3), (3, 2), (1, 4), (5, -1), (0, 1), (2, -5)]:
            x = (a, b * s[1], b * s[2], b * s[3])
            pts.append((ray(mul(x, w)), s, w))
dg = sorted({p[0] for p in pts} - HUR)
unit = [g for g in dg if int(round(sum(x*x for x in g) ** 0.5)) ** 2 == sum(x*x for x in g)]
bad = 0; cnt = 0
for g, h in itertools.combinations(dg, 2):
    cnt += 1
    if has_law(g, h): bad += 1; print('LAW on dg lines:', g, h)
print('(2) dg-line points', len(dg), '(rational unit among them:', len(unit), ') | pairs', cnt, '| with a law', bad, '| %.0f s' % (time.time() - t0)); ok &= (bad == 0)
# a pair off the dg lines keeps the test honest: the octahedral pair has a law
e = (0, 1, 1, 0); g0 = mul(e, OLD[0]); h0 = mul(mul(e, g0), conj(e)); f = has_law(ray(g0), ray(h0)); print('octahedral pair: law', f); ok &= f
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
