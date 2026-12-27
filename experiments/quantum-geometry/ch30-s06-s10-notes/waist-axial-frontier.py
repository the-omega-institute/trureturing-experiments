"""Replay for waist-axial-frontier.md (Section 30.6.3 of the book, table of axial limits).

Two equal waist routes end at the pointers j and P = (0, 32039, -6840)/32761.  Free quarter turns and
at most four gates of squared norm 5 reach exactly the unit vectors (X, Y, Z)/625.  The program builds
that orbit from the six poles, compares it with a direct enumeration of the sphere of radius 625,
finds the least cosine gap |32761 Y - 625*32039| under each axial limit |X| <= 625 tau, replays the
witness words, and checks the fractions printed in the book.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/waist-axial-frontier.py
"""
import sys as _sys

_SEEN = {}
_FAILED = []


def expect(condition, label):
    """Count one check.  Print a line the first time a label is met; record failures."""
    good = bool(condition)
    first = label not in _SEEN
    _SEEN[label] = _SEEN.get(label, 0) + 1
    if not good:
        _FAILED.append(label)
        print("FAIL " + label)
    elif first:
        print("ok   " + label)
    return good


def finish():
    total = sum(_SEEN.values())
    print("checks by label: %d labels, %d evaluations" % (len(_SEEN), total))
    if _FAILED:
        print("FAIL %d of %d checks" % (len(_FAILED), total))
        _sys.exit(1)
    print("PASS %d checks" % total)



from fractions import Fraction as F
from itertools import product
from math import isqrt

def turn(point, axis, t):
    j, k = (axis+1)%3, (axis+2)%3
    a, b = point[j], point[k]
    answer = list(point)
    answer[axis] *= 1+t*t
    answer[j] = (1-t*t)*a-2*t*b
    answer[k] = 2*t*a+(1-t*t)*b
    return tuple(answer)

a,b,d,e = 745,144,756,65
norm = a*a+b*b
expect(norm == d*d+e*e, 'norm == d*d+e*e')
u,v = F(a*d+b*e,norm), F(a*e-b*d,norm)
c,s = u*u-v*v, 2*u*v
expect(c*c+s*s == 1 and s.denominator == c.denominator, 'c*c+s*s == 1 and s.denominator == c.denominator')
D,Y,Z = c.denominator,c.numerator,s.numerator
print("target", (0,Y,Z), "/", D, "Gram determinant", s*s)

letters = list(product(range(3),(-2,2)))
primitive = [p for p in product(range(25),repeat=3)
             if sum(a*a for a in p)%25 == 0 and any(a%5 for a in p)]
expect(all(sum(all(a%25 == 0 for a in turn(p,i,t))
               for i,t in letters) == 1 for p in primitive), 'all(sum(all(a%25 == 0 for a in turn(p,i,t)) for i,t in letters) == 1 for p in primitive)')
print("unique mod-25 descents:", len(primitive))

poles = {tuple(sign*int(k == i) for k in range(3))
         for i,sign in product(range(3),(-1,1))}
points = poles
for _ in range(4):
    points = {tuple(5*a for a in p) for p in points} | {
        turn(p,i,t) for p in points for i,t in letters}
N = 625
squares = {z*z: z for z in range(N+1)}
sphere = set()
for x in range(-N,N+1):
    rem = N*N-x*x
    for y in range(-isqrt(rem),isqrt(rem)+1):
        z = squares.get(rem-y*y)
        if z is not None:
            sphere.update(((x,y,z),(x,y,-z)))
expect(points == sphere, 'points == sphere')
gap = lambda p: abs(D*p[1]-Y*N)
dot = lambda p: Y*p[1]+Z*p[2]
frontier = []
best = 2*D*N
for x,value in sorted({(abs(p[0]),gap(p)) for p in sphere}):
    if value < best:
        frontier.append((x,value))
        best = value
expect(frontier == [(0,367775),(12,72926),(41,25357)], 'frontier == [(0,367775),(12,72926),(41,25357)]')
for p,word,target in (
    ((0,0,1),((0,2),(0,2)),(0,600,-175)),
    ((0,1,0),((0,2),(1,-2),(1,-2),(2,2)),(12,609,-140)),
    ((1,0,0),((1,-2),(0,2),(1,-2),(2,2)),(41,612,-120))):
    for i,t in word:
        p = turn(p,i,t)
    expect(tuple(a*5**(4-len(word)) for a in p) == target, 'tuple(a*5**(4-len(word)) for a in p) == target')
    expect((abs(target[0]),gap(target)) in frontier, '(abs(target[0]),gap(target)) in frontier')
print("depth-four points:",len(sphere),"frontier:",frontier)
print("minimum axial numerator at scalar optimum:",min(abs(p[0]) for p in sphere if gap(p) == best))
overlap = max(map(dot,sphere))
print("nearest full:",sorted(p for p in sphere if dot(p) == overlap),
      "squared chord:",F(2*(D*N-overlap),D*N))

for x,y,z,n in ((0,Y,Z,D),(41,612,-120,N)):
    rolled = (5*x,3*y-4*z,4*y+3*z)
    expect(3*rolled[1]+4*rolled[2] == 25*y, '3*rolled[1]+4*rolled[2] == 25*y')
    expect(rolled[0] == 5*x and sum(a*a for a in rolled) == (5*n)**2, 'rolled[0] == 5*x and sum(a*a for a in rolled) == (5*n)**2')
print("common-roll checks passed; Landau coefficient factor:",1-c)

# Values printed in the book.
expect(F(367775, 625*32761) == F(14711, 819025), 'least gap for tau < 12/625 is 14711/819025')
expect(F(72926, 625*32761) == F(72926, 20475625), 'least gap for 12/625 <= tau < 41/625 is 72926/20475625')
expect(F(25357, 625*32761) == F(25357, 20475625), 'least gap for tau >= 41/625 is 25357/20475625')
expect(F(25357, 2*625*32761) == F(25357, 40951250), 'half the last gap: cosine error 25357/40951250 allows a common report')
expect(gap((0, 600, -175)) == 367775 and (0, 600, -175) in sphere, '(0,600,-175)/625 attains the gap at zero axial component')
expect(Z != 0 and -120 != 0, 'target and witness both have nonzero k coordinate (full Gram rank)')

def hamilton(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v, s*v-x*w+y*t+z*u, s*w+x*v-y*u+z*t)

for axis, t in letters:
    q = [1, 0, 0, 0]
    q[1+axis] = t
    q = tuple(q)
    qbar = (q[0], -q[1], -q[2], -q[3])
    for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (3, -2, 7)):
        expect(hamilton(hamilton(q, (0, *v)), qbar) == (0, *turn(v, axis, t)), 'turn() is the Hamilton conjugation v -> q v conj(q) with q = 1 + t e_axis')

finish()
