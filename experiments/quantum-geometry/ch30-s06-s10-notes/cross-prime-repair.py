"""Replay for cross-prime-repair.md (Section 30.6.3 of the book, the cross-prime repair example).

The full alphabet of squared norm 181 has 182 letters; deleting the six axial letters and the 24
proper Clifford conjugates of 9 + 6i - 8k leaves 152.  The program checks the interchange table
A G = G A of 1092 projective products with the six letters of squared norm 5, the 182 distinct
isotropic image lines modulo 181, the ancestry of the target t = (0, 32039, -6840)/32761 and of its two
one-step predecessors, the four-letter repair word from -j, and the exact identities behind the
unordered two-aperture comparison H >= J on 343 rational configurations.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/cross-prime-repair.py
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



from itertools import product
from math import gcd, isqrt, atan2, pi
from fractions import Fraction as F

p = 181
def alphabet(n):
    out = set()
    for v in product(range(-isqrt(n), isqrt(n)+1), repeat=3):
        if any(x % 2 for x in v):
            continue
        k = n - sum(x*x for x in v)
        if k > 0 and isqrt(k)**2 == k:
            out.add((isqrt(k), *v))
    return out

# e_a e_b = sign[a][b] e_(a xor b), in the basis 1,i,j,k.
sign = ((1,1,1,1), (1,-1,1,-1), (1,-1,-1,1), (1,1,-1,-1))
def multiply(q, r):
    out = [0]*4
    for a,b in product(range(4), repeat=2):
        out[a^b] += sign[a][b]*q[a]*r[b]
    return tuple(out)
def conj(q):
    return (q[0], *(-x for x in q[1:]))
def projective(q):
    return min(q, tuple(-x for x in q))
def turn(q, point):
    x,y,z,d = point
    v = multiply(multiply(q,(0,x,y,z)),conj(q))
    expect(v[0] == 0, 'v[0] == 0')
    ds = d*sum(t*t for t in q)
    h = gcd(*v[1:],ds)
    out = tuple(t//h for t in (*v[1:],ds))
    expect(sum(t*t for t in out[:3]) == out[3]**2, 'sum(t*t for t in out[:3]) == out[3]**2')
    return out

A,G = alphabet(p), alphabet(5)
B = {q for q in A if sum(x != 0 for x in q[1:]) > 1 and
     (q[0], sorted(map(abs,q[1:]))) != (9,[0,6,8])}
expect((len(A),len(B),len(G)) == (182,152,6), '(len(A),len(B),len(G)) == (182,152,6)')
expect(all(conj(q) in B for q in B), 'all(conj(q) in B for q in B)')
left = {projective(multiply(a,g)) for a,g in product(A,G)}
right = {projective(multiply(g,a)) for g,a in product(G,A)}
expect(left == right and len(left) == len(A)*len(G), 'left == right and len(left) == len(A)*len(G)')
print("projective products, retained letters:",len(left),len(B))

def line(v):
    x = next(t for t in v if t % p)
    return tuple(t*pow(x,-1,p)%p for t in v)
images = set()
for q in A:
    cols = [multiply(multiply(q,tuple(int(i == j) for i in range(4))),conj(q))[1:]
            for j in (1,2,3)]
    lines = {line(v) for v in cols if any(x%p for x in v)}
    expect(len(lines) == 1, 'len(lines) == 1')
    h = lines.pop()
    expect(sum(x*x for x in h)%p == 0 and h not in images, 'sum(x*x for x in h)%p == 0 and h not in images')
    images.add(h)
    if q in B:
        expect(all(h), 'all(h)')
expect(len(images) == p+1, 'len(images) == p+1')
print("distinct modular image lines:",len(images))

poles = {(a,b,c,1) for a,b,c in product((-1,0,1),repeat=3) if a*a+b*b+c*c == 1}
for v in poles:
    ends = [turn(q,v) for q in A]
    expect(ends.count(v) == 2 and all(w==v or w[3]==p for w in ends), 'ends.count(v) == 2 and all(w==v or w[3]==p for w in ends)')

def ancestry(v):
    word = []
    while v[3] > 1:
        choices = [(q,turn(q,v)) for q in A]
        down = [(q,w) for q,w in choices if w[3]*p == v[3]]
        expect(len(down) == 1, 'len(down) == 1')
        expect(all(w[3] in (v[3]//p,v[3]*p) for q,w in choices), 'all(w[3] in (v[3]//p,v[3]*p) for q,w in choices)')
        q,v = down[0]
        word.append(q)
    expect(v in poles, 'v in poles')
    return word,v

t = turn((180,-19,0,0),(0,1,0,1))
expect(t == (0,32039,-6840,32761), 't == (0,32039,-6840,32761)')
path,root = ancestry(t)
expect(all(q not in B for q in path), 'all(q not in B for q in path)')
print("target ancestry:",path,root)
candidates = []
for g in sorted(G):
    u = turn(conj(g),t)
    if u[3] == p*p:
        path,root = ancestry(u)
        expect(any(q not in B for q in path), 'any(q not in B for q in path)')
        candidates.append(g)
        print("one-five predecessor:",g,path,root)
    else:
        expect(u[3] == 5*p*p, 'u[3] == 5*p*p')
expect(len(candidates) == 2, 'len(candidates) == 2')

v = (0,-1,0,1)
word = [(7,-8,2,8),(1,4,-8,10),(1,0,0,-2),(1,0,-2,0)]
for q in word:
    expect(q in (B if sum(x*x for x in q)==p else G), 'q in (B if sum(x*x for x in q)==p else G)')
    v = turn(q,v)
expect(v == t, 'v == t')
print("two-five repair:",v)
r,s = F(t[1],t[3]),-F(t[2],t[3])
print("Gram determinant:",s*s)

def circle(x):
    return ((1-x*x)/(1+x*x), 2*x/(1+x*x))
count = 0
for a,b,u in product(map(F,range(-3,4)),repeat=3):
    v,w = circle(a),circle(b)
    X,Y = circle(u)
    def read(v):
        x,y = v
        return X*x-Y*y, Y*x+X*y
    v,w = read(v),read(w)
    # Vary gain and offset and erase both kinds of label.
    gain,offset = 1+abs(u),a-b
    rows = sorted(tuple(sorted(gain*z*z+offset for z in pair))
                  for pair in zip(v,w))
    H = abs(sum(rows[0])-sum(rows[1]))
    J2 = 2*sum((x-y)**2 for x,y in rows)
    c = v[0]*w[0]+v[1]*w[1]
    d = v[0]*w[1]-v[1]*w[0]
    C = v[0]*w[0]-v[1]*w[1]
    S = v[0]*w[1]+v[1]*w[0]
    expect(H**2 == 4*gain**2*c*c*C*C, 'H**2 == 4*gain**2*c*c*C*C')
    expect(J2 == 4*gain**2*d*d*S*S, 'J2 == 4*gain**2*d*d*S*S')
    expect((H**2 >= J2) == (C*C >= d*d), '(H**2 >= J2) == (C*C >= d*d)')
    count += 1
print("exact unordered comparison cases:",count)
print("waist limiting frequency: %.12f" % (2*atan2(r,s)/pi))

# Values printed in the book.
expect(ancestry(t)[0] == [(9, 10, 0, 0), (9, 10, 0, 0)], 'the descending letters of t are 9+10i, 9+10i (deleted)')
expect(sorted(candidates) == [(1, 0, -2, 0), (1, 0, 2, 0)], 'only 1 -+ 2j keep the denominator 181^2')
expect(abs(2*atan2(r, s)/pi - 0.866098333147) < 5e-13, 'limiting frequency (2/pi) arctan(32039/6840) = 0.866098333147...')
expect((r, s) == (F(32039, 32761), F(6840, 32761)), 'absolute overlap c = 32039/32761 and d = 6840/32761')

finish()
