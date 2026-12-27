"""Replay for adaptive-bridge-address.md (Section 30.6.3 of the book, worked example on the bridge defect).

The two waist arms are swept over the 64 native addresses q -> L q conj(R), L, R in (1 +- i +- j +- k)/2,
and only the unlabelled pool of the 128 squared readings Re(L q conj(R))^2 is kept.  The program builds
the 64 gate matrices from Hamilton multiplication, checks that the closed bridge and the defect H = 3/4
give the same pool, that the pooled statistic F selects the address (u, u), that the marked reading moves
from 5625/11554 to 5929/11554, and that the doubled-angle separation inverts to H = 3/4.  It checks the
bridge cochain identities and runs a finite floating-point grid of the decoder with bounded errors.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/adaptive-bridge-address.py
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


from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import asin, atan, cos, pi, sin, sqrt, tan

def matrix(w, x, y, z):
    return (complex(w, x), complex(y, z), complex(-y, z), complex(w, -x))

def mm(a, b):
    return tuple(a[2*r]*b[c]+a[2*r+1]*b[2+c] for r, c in product(range(2), repeat=2))

def dagger(a):
    return tuple(a[k].conjugate() for k in (0, 2, 1, 3))

def move(left, right, q):
    return mm(mm(left, q), dagger(right))

def coords(a):
    return tuple(map(int, (a[0].real, a[0].imag, a[1].real, a[1].imag)))

basis = [matrix(*(int(j == k) for j in range(4))) for k in range(4)]
octants = [matrix(1, *s) for s in product((-1, 1), repeat=3)]
addresses = list(product(octants, repeat=2))
maps = [tuple(coords(move(l, r, e)) for e in basis) for l, r in addresses]
rows = [tuple(col[0] for col in gate) for gate in maps]
plane = [row[:2] for row in rows]
u = matrix(1, 1, 1, 1)
axial, diagonal = [addresses.index(pair) for pair in ((u, u), (u, dagger(u)))]
expect(len(set(maps)) == 64, 'len(set(maps)) == 64')
expect(Counter(tuple(sorted(abs(j) for j in row)) for row in plane) == {(0, 0):16, (0, 4):16, (2, 2):32}, 'Counter(tuple(sorted(abs(j) for j in row)) for row in plane) == {(0, 0):16, (0, 4):16, ...')
expect(plane[axial] == (4, 0) and plane[diagonal] == (-2, -2), 'plane[axial] == (4, 0) and plane[diagonal] == (-2, -2)')

def exact(rows, q):
    a, b = int(q.real), int(q.imag)
    return tuple(Q((x*a+y*b)**2, 16*(a*a+b*b)) for x, y in rows)

def moment(y):
    n = len(y)
    gain = 4*sum(y)/n
    return 64*(sum(v*v for v in y)/n)/gain**2-9, gain

closed, opened = complex(75, 77), complex(77, 75)
first = complex(180, 19)*closed
expect(complex(745, 144)*181 == complex(756, 65)*complex(180, 19), 'complex(745, 144)*181 == complex(756, 65)*complex(180, 19)')
expect(closed*complex(76, -1)**2 == 5777*opened, 'closed*complex(76, -1)**2 == 5777*opened')
a, b, c = (exact(plane, q) for q in (first, closed, opened))
expect(Counter(a+b) == Counter(a+c), 'Counter(a+b) == Counter(a+c)')
f, gain = moment(a+b)
expect(f < 0 and gain == 1, 'f < 0 and gain == 1')
expect(b[axial] != c[axial], 'b[axial] != c[axial]')
print(f"pool={len(a+b)} F={f} axial={b[axial]}->{c[axial]} delta={c[axial]-b[axial]}")

units = [matrix(*s) for s in product((-1, 1), repeat=4)]
units += [tuple(2*s*x for x in e) for s, e in product((-1, 1), basis)]
for l, r in product(units, repeat=2):
    cols = [coords(move(l, r, e)) for e in basis[:2]]
    mounted = [tuple(sum(x*y for x, y in zip(row, col)) for col in cols) for row in rows]
    expect(Counter(exact(mounted, closed)) == Counter(exact(mounted, opened)), 'Counter(exact(mounted, closed)) == Counter(exact(mounted, opened))')
    expect(Counter(exact(mounted, first)) == Counter(exact(mounted, 1j*first)), 'Counter(exact(mounted, first)) == Counter(exact(mounted, 1j*first))')
    v, w, z = (exact(mounted, q) for q in (closed, opened, 1j*opened))
    expect(all(x in (y, t) for x, y, t in zip(v, w, z)), 'all(x in (y, t) for x, y, t in zip(v, w, z))')
    for x, y in set(mounted):
        q = complex(x, y) or 1
        row = [(x, y)]
        expect(exact(row, q*complex(76, 1)) == exact(row, q*complex(76, -1)), 'exact(row, q*complex(76, 1)) == exact(row, q*complex(76, -1))')
print(f"native mount pairs={len(units)**2} single-mark and fixed-address witnesses agree")

original = (complex(180, 19), 1)
reflected = (1j, complex(19, 180))
a, b = [tuple(exact(plane, q) for q in pair) for pair in (original, reflected)]
expect(Counter(a[0]+a[1]) == Counter(b[0]+b[1]), 'Counter(a[0]+a[1]) == Counter(b[0]+b[1])')
expect(moment(a[0]+a[1])[0] > 0, 'moment(a[0]+a[1])[0] > 0')
expect(sorted(row[diagonal] for row in a) == sorted(row[diagonal] for row in b), 'sorted(row[diagonal] for row in a) == sorted(row[diagonal] for row in b)')
expect(sorted(row[axial] for row in a) == [Q(32400,32761), 1], 'sorted(row[axial] for row in a) == [Q(32400,32761), 1]')
expect(sorted(row[axial] for row in b) == [0, Q(361,32761)], 'sorted(row[axial] for row in b) == [0, Q(361,32761)]')

values = (0, 1, 2, 2, -1, 0, 1)
rim = (1, 2, 3, 4, 5, 6, 1)
def edges(lam):
    return {(i,j):(values[j]-values[i])*(lam if {i,j} == {3,4} else 1)
            for i,j in product(range(7), repeat=2)}
for lam in (Q(1), Q(3,4), Q(1,2), Q(1,4), Q(0)):
    e = edges(lam)
    H = sum(e[i,j] for i,j in zip(rim, rim[1:]))
    expect(H == e[0,3]+e[3,4]+e[4,0] == 3*(1-lam), 'H == e[0,3]+e[3,4]+e[4,0] == 3*(1-lam)')
    expect(e[3,0]+e[0,4] == -3, 'e[3,0]+e[0,4] == -3')
    def face(i,j,k):
        return e[i,j]+e[j,k]+e[k,i]
    expect(all(face(j,k,l)-face(i,k,l)+face(i,j,l)-face(i,j,k) == 0
               for i,j,k,l in product(range(7), repeat=4)), 'all(face(j,k,l)-face(i,k,l)+face(i,j,l)-face(i,j,k) == 0 for i,j,k,l in product(range(7...')
print("bridge stations=5 full-simplex checks=12005 hub detour=-3")

def readings(angles, gain, eps=0, eta=0, pattern=0):
    out = []
    for arm, theta in enumerate(angles):
        for k, (x,y) in enumerate(plane):
            sign = 1 if (k+arm*(pattern+1)) % (pattern+2) else -1
            ang = theta+sign*eta
            val = (x*cos(ang)+y*sin(ang))**2/16
            error = sign if pattern < 2 else (1 if val > 0.56 else -1)
            out.append(gain*val+error*eps)
    return out

d0 = 2*atan(19/180)
d3 = d0+4*atan(3/57)
def decoded(y):
    f, g = moment(y)
    idx, scale = (diagonal, 4) if f >= 0 else (axial, 2)
    clip = sqrt(24)/5
    w = [min(clip, max(-clip, scale*y[j]/g-1)) for j in (idx, idx+64)]
    d = min(d3, max(d0, abs(asin(w[0])-asin(w[1]))))
    return 57*tan((d-d0)/4), idx

worst, flips, trials = 0, 0, 0
gain, eta = Q(7,5), Q(1,840)
eps = gain/560
t = eps/gain+eta
expect(t == Q(1,336), 't == Q(1,336)')
for k, h4 in product(range(257), (0, 3, 6, 9, 12)):
    H = h4/4
    clock = pi*k/257
    angles = (clock+atan(144/745), clock+atan(65/756)-2*atan(H/57))
    recovered, clean_idx = decoded(readings(angles, 1))
    expect(abs(recovered-H) < 1e-11, 'abs(recovered-H) < 1e-11')
    for pattern in range(3):
        recovered, idx = decoded(readings(angles, gain, eps, eta, pattern))
        error = abs(recovered-H)
        expect(error <= 1860*t, 'error <= 1860*t')
        worst = max(worst, error/t)
        flips += idx != clean_idx
        trials += 1
expect(flips > 0, 'flips > 0')
print(f"clean inversions=1285 noisy trials={trials} branch flips={flips} max error/t={worst:.6f}")

# Address rule: the sign of F bounds the coordinate that is not read (exact, rational spins).
half = Q(1, 2)
branches = set()
for x, y in product(range(-6, 7), repeat=2):
    if x or y:
        q1 = complex(x, y)
        for h4 in (0, 3, 6, 9, 12):
            q2 = q1*complex(180, -19)*complex(4*57, -h4)**2
            arms = (q1, q2)
            pool = [exact(plane, q) for q in arms]
            f = moment(pool[0]+pool[1])[0]
            cs = [(Q(int(q.real)**2-int(q.imag)**2, int(q.real)**2+int(q.imag)**2),
                   Q(2*int(q.real)*int(q.imag), int(q.real)**2+int(q.imag)**2)) for q in arms]
            expect(f == 1-cs[0][1]**2-cs[1][1]**2 == (sum(c*c-t*t for c, t in cs))/2,
                   "F = 1 - sin^2(2 w1) - sin^2(2 w2), the mean of cos(4 w) over the arms")
            idx, read, other = (diagonal, 1, 0) if f >= 0 else (axial, 0, 1)
            branches.add(idx)
            marks = [4*row[idx]-1 if f >= 0 else 2*row[idx]-1 for row in pool]
            expect(marks == [c[read] for c in cs],
                   "the selected address reads sin(2w) if F >= 0 and cos(2w) if F < 0")
            expect(max(c[other]**2 for c in cs) >= half,
                   "the unread coordinate is at least 1/sqrt(2) in absolute value on some arm")
            expect(cs[0][other]*cs[1][other] > 0, "the unread coordinate has the same sign on both arms")
expect(branches == {axial, diagonal}, "both branches of the address rule occur")

# Values printed in the book.
a, b, c = (exact(plane, q) for q in (first, closed, opened))
expect((b[axial], c[axial]) == (Q(5625, 11554), Q(5929, 11554)), 'marked reading moves from 5625/11554 to 5929/11554')
w1, w2 = 2*float(b[axial])-1, 2*float(c[axial])-1
expect(abs(abs(asin(w1)-asin(w2)) - 4*atan(1/76)) < 1e-12, 'arm-two marks differ by the Cayley angle 4 arctan(1/76)')
wf = 2*float(a[axial])-1
d = abs(asin(wf)-asin(w2))
expect(abs(d - (2*atan(19/180)+4*atan(1/76))) < 1e-12, 'doubled separation d = 2 arctan(19/180) + 4 arctan(1/76)')
expect(abs(57*tan((d-2*atan(19/180))/4) - 0.75) < 1e-12, 'H = 57 tan((d - 2 arctan(19/180))/4) = 3/4')
expect(2*atan(19/180)+4*atan(3/57) < 3/7 < pi/4, 'doubled separation stays below pi/4 for 0 <= H <= 3')

finish()
