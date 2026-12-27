"""Three added rational labels, at least one of them on one of the four lines 1, i, j, k: exact census.
triples.py leaves the twelve Hurwitz lines out of its pool.  A label on one of the eight old lines is an old label.
A label on 1, i, j or k adds no address with the old labels, but together with another new label y it does add
the addresses y conj(k) and k conj(y); so these triples are a separate case, tested here.
The 96 maps x -> o x conj(o) v keep the old labels and permute the four lines 1, i, j, k transitively, and the 24 maps
with v = 1 fix the line 1 and permute i, j, k transitively.  So one label may be taken to be 1, and a second label on
i, j, k may be taken to be i.
Cases:  A  {1, y, y'}      y, y' rational non-Hurwitz lines with denominator <= D
        B  {1, i, y}       y as above
        C  {1, i, j}
Only the definitions of triples.py are used (law: exact rank comparison over Q).
usage: python3 hurwitz_triples.py D"""
import sys, time
from itertools import combinations
from triples import OLD, law, addresses, rational_rays, mul, conj, ray, OLDADDR

D = int(sys.argv[1])
ok = True
ONE = (1, 0, 0, 0); I = (0, 1, 0, 0); J = (0, 0, 1, 0)
# controls ------------------------------------------------------------------------------------
f, n, r = law(OLDADDR); print('eight old labels alone: law', f, '| lines', n); ok &= (not f)
e = (0, 1, 1, 0); g0 = mul(e, OLD[0]); h0 = mul(mul(e, g0), conj(e))
f2 = law(addresses(OLD + [g0, h0]))[0]
f3 = law(addresses(OLD + [g0, h0, ONE]))[0]
print('octahedral pair: law', f2, '| the same pair with the label 1: law', f3); ok &= f2 and f3
a0 = addresses(OLD + [ONE]); print('label 1 alone adds', len(a0 - OLDADDR), 'address lines'); ok &= (a0 == OLDADDR)
y0 = (4, 3, 0, 0)
a1 = addresses(OLD + [y0]); a2 = addresses(OLD + [y0, ONE])
print('label 1 next to (4+3i)/5 adds', len(a2 - a1), 'address lines'); ok &= (len(a2 - a1) == 2)
# census --------------------------------------------------------------------------------------
R, hur = rational_rays(D)
print('rational non-Hurwitz lines with denominator <=', D, ':', len(R))
t0 = time.time(); found = []
side = {y: frozenset(addresses(OLD + [y, ONE])) for y in R}          # addresses of old labels, 1 and y
tested = 0; minlines = 99
for a in range(len(R)):
    y = R[a]
    for b in range(a + 1, len(R)):
        z = R[b]
        q = mul(y, conj(z))
        A = set(side[y]); A |= side[z]; A.add(ray(q)); A.add(ray(conj(q)))
        f, n, r = law(A); tested += 1
        if n < minlines: minlines = n
        if f: found.append(('A', y, z, n, r)); print('LAW FOUND: 1,', y, z, '| lines', n, '| rank', r, flush=True)
    if a % 61 == 0: print('case A: first label index', a, '| tested', tested, '| laws', len(found), '| %.0f s' % (time.time() - t0), flush=True)
# spot check of the shortcut against the direct address computation
for (a, b) in [(0, 1), (7, 300), (100, 487), (250, 251)]:
    if b < len(R):
        A = set(side[R[a]]); A |= side[R[b]]; q = mul(R[a], conj(R[b])); A.add(ray(q)); A.add(ray(conj(q)))
        ok &= (A == addresses(OLD + [ONE, R[a], R[b]]))
print('case A  {1, y, y\'}: tested', tested, '| with a law:', len(found), '| fewest address lines met:', minlines)
nA = len(found); tb = 0
for y in R:
    f, n, r = law(addresses(OLD + [ONE, I, y])); tb += 1
    if f: found.append(('B', y, n, r)); print('LAW FOUND: 1, i,', y, '| lines', n, '| rank', r, flush=True)
print('case B  {1, i, y}: tested', tb, '| with a law:', len(found) - nA)
f, n, r = law(addresses(OLD + [ONE, I, J]))
print('case C  {1, i, j}: law', f, '| lines', n, '| rank', r)
if f: found.append(('C',))
print('RESULT:', 'controls as expected' if ok else 'CONTROL FAILED', '| census: no law' if not found else '| census: %d laws' % len(found))
sys.exit(0 if ok else 1)
