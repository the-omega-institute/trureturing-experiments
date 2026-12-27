"""Second proof (section 3 of the review), steps 3 and 4: the four lines and the eight labels.
Uses the definitions of sextic_spot.py (from its first function up to where it reads the certificate): the twelve forms
o_k(q) = (q1+q2)^2 * [f_k(q) + f_k(conj q) + f_k(sigma q) + f_k(sigma conj q)] and their Haar means.

Step 3.  On the line g = (s, x, x, 0) put N = s^2 + 2 x^2 and
    F = N o_c2 + (4 x^2 - s^2) o_f1 - 2 s^2 o_f2 - 4 N o_e1.
Checked here: F vanishes at every address of U + {g, sigma(g)} and of U + {g, sigma(g) k} for all integers |s|, |x| <= 6
not both zero.  At a fixed address (a product of two labels, each constant or linear in (s, x)) F is homogeneous in
(s, x) of degree at most 14, and the grid has more than 14 different ratios s : x, so F vanishes there identically.
Its Haar mean is C0 * N, which is not zero.  So no point of this line carries a law.
The other three lines {a=0, b=-c}, {c=0, d=a}, {b=0, d=-a} are images of this one under conjugation by k and right
multiplication by k and by i.  Checked here as identities of linear maps: these maps permute the four lines, keep the
eight labels as a set, and carry the two types of pairs (h = sigma(g), h = sigma(g) k) to the two types.

Step 4.  For g one of the eight labels the ten labels are just the eight, and o_c2 vanishes at all their addresses
while its Haar mean is C0, which is not zero.
Exit code 0 iff everything is as stated; the last line is RESULT: as stated or RESULT: FAILED."""
import os, random, sys
from fractions import Fraction
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
src = open(os.path.join(HERE, 'sextic_spot.py'), encoding='utf-8').read()
src = 'def mul(p, q):' + src.split('def mul(p, q):', 1)[1].split('lines = [l.split()')[0]
exec(compile(src, 'sextic_spot.py', 'exec'))

def ray(p):
    g = 0
    for v in p: g = gcd(g, abs(v))
    p = tuple(v // g for v in p)
    for v in p:
        if v: return p if v > 0 else tuple(-w for w in p)
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
I, K = (0, 1, 0, 0), (0, 0, 0, 1)
BASIS = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
def addresses(g, h):
    lab = OLD + [g, h]; return {mul(x, conj(y)) for x in lab for y in lab}
def F(s, x, q, shift=0):
    n = s*s + 2*x*x; o = orbit(q); y = x + shift
    return n*o['c2'] + (4*y*y - s*s)*o['f1'] - 2*s*s*o['f2'] - 4*n*o['e1']
def types(g): return (sigma(g), mul(sigma(g), K))

pts = [(s, x) for s in range(-6, 7) for x in range(-6, 7) if (s, x) != (0, 0)]
ratios = {Fraction(s, x) if x else None for s, x in pts}
check('step 3: the grid has more than 14 different ratios s : x', len(ratios) > 14, str(len(ratios)))
for t in (0, 1):
    good = all(F(s, x, q) == 0 for s, x in pts for q in addresses((s, x, x, 0), types((s, x, x, 0))[t]))
    check('step 3: F vanishes at all addresses of U + {g, %s}, g = (s,x,x,0), %d integer points' % (('sigma(g)', 'sigma(g) k')[t], len(pts)), good)
check('step 3: mean F = C0 * N, because o_f1, o_f2, o_e1 have mean zero and o_c2 has mean C0 = %s' % C0,
      MEAN['f1'] == 0 and MEAN['f2'] == 0 and MEAN['e1'] == 0 and MEAN['c2'] == C0 and C0 != 0)
bad = sum(any(F(s, x, q, 1) != 0 for q in addresses((s, x, x, 0), sigma((s, x, x, 0)))) for s, x in pts)
check('control: with x replaced by x+1 in one coefficient F fails to vanish', bad > len(pts)//2, '(at %d of %d points)' % (bad, len(pts)))

GEN = {'b=c, d=0': lambda s, x: (s, x, x, 0), 'a=0, b=-c': lambda s, x: (0, x, -x, s),
       'c=0, d=a': lambda s, x: (s, x, 0, s), 'b=0, d=-a': lambda s, x: (s, 0, x, -s)}
TEST = {'b=c, d=0': lambda g: g[1] == g[2] and g[3] == 0, 'a=0, b=-c': lambda g: g[0] == 0 and g[1] == -g[2],
        'c=0, d=a': lambda g: g[2] == 0 and g[3] == g[0], 'b=0, d=-a': lambda g: g[1] == 0 and g[3] == -g[0]}
check('the four parametrisations lie on their lines', all(TEST[l](GEN[l](s, x)) for l in GEN for s, x in pts))
MAPS = {'conjugation by k': lambda g: mul(mul(K, g), conj(K)), 'right multiplication by k': lambda g: mul(g, K),
        'right multiplication by i': lambda g: mul(g, I)}
perm = True; reached = {'b=c, d=0'}
for f in MAPS.values():
    for l in GEN:                                         # a line is spanned by two points; the maps are linear
        hit = [m for m in TEST if TEST[m](f(GEN[l](1, 0))) and TEST[m](f(GEN[l](0, 1)))]
        perm = perm and len(hit) == 1
        if l in reached and hit: reached.add(hit[0])
for f in MAPS.values():                                   # second pass to close the orbit
    for l in list(reached):
        reached |= {m for m in TEST if TEST[m](f(GEN[l](1, 0))) and TEST[m](f(GEN[l](0, 1)))}
check('step 3: each of the three maps permutes the four lines, and the orbit of {b=c, d=0} is all four', perm and reached == set(GEN), str(sorted(reached)))
check('step 3: the three maps, and sigma, keep the eight labels as a set of rays',
      all({ray(f(u)) for u in OLD} == {ray(u) for u in OLD} for f in list(MAPS.values()) + [sigma]))
def mat(fn): return tuple(fn(e) for e in BASIS)
def same(A, B): return A == B or A == tuple(tuple(-v for v in r) for r in B)
carry = True; swaps = []
for name, f in MAPS.items():
    A = [mat(lambda g, t=t: f(types(g)[t])) for t in (0, 1)]          # g -> f(h), h of type t
    B = [mat(lambda g, t=t: types(f(g))[t]) for t in (0, 1)]          # g -> the type-t partner of f(g)
    keep = same(A[0], B[0]) and same(A[1], B[1]); swap = same(A[0], B[1]) and same(A[1], B[0])
    carry = carry and (keep or swap)
    if swap: swaps.append(name)
check('step 3: each map carries the two types of pairs to the two types (linear-map identities up to sign)', carry, 'exchanged by: ' + ', '.join(swaps))

HUR = {ray(q) for q in addresses(OLD[0], OLD[1])}
check('step 4: the addresses of the eight labels are the twelve Hurwitz rays', len(HUR) == 12 and all(sum(v*v for v in q) in (1, 4) for q in HUR), str(len(HUR)))
check('step 4: o_c2 vanishes at all of them, and its mean C0 is not zero', all(orbit(q)['c2'] == 0 for q in HUR) and C0 != 0)
check('step 4: sigma(u) and sigma(u) k are again labels, so nothing is added to the eight when g is a label',
      all(ray(h) in {ray(u) for u in OLD} for u in OLD for h in types(u)))
g = mul((0, 1, 1, 0), OLD[0])
check('control: at g = (i+j)(1+i+j+k), where a law exists, o_c2 does not vanish at all addresses of U + {g, sigma(g)}',
      any(orbit(q)['c2'] != 0 for q in addresses(g, sigma(g))))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
