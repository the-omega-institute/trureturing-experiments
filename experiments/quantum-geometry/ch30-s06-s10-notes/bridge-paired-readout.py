"""Replay for bridge-paired-readout.md (Section 30.6.3 of the book, paired readings on the outer rim).

The two routes are read at the 64 addresses q -> L q conj(R) in two exposures at the conjugate zeros
1/2 +- i gamma_1 with the prime 17.  The program checks the bridge cochains, the coefficient classes of
the squared contrast (16 zero, 16 full gain, 32 half gain), the radii R0 = 19/181 and S = 6840/32761,
the common report of 32 rows, the sharp raw-error thresholds for 17-32, 33-48 and 49-64 retained rows
at the four altered stations (rational bounds for pi, log 17 and sine over the whole ordinate
enclosure), and replays the collisions with explicit raw projections.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/bridge-paired-readout.py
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
from math import atan2, cos, isqrt, log, pi, sin, sqrt
from cmath import exp, phase

f = (0, 1, 2, 2, -1, 0, 1)
stations = []
for lam in map(Q, (1, "3/4", "1/2", "1/4", 0)):
    def edge(i, j):
        return (f[j]-f[i])*(lam if {i,j} == {3,4} else 1)
    def walk(v):
        return sum(edge(i,j) for i,j in zip(v,v[1:]))
    def face(i,j,k):
        return walk((i,j,k,i))
    H = walk((1,2,3,4,5,6,1))
    expect(H == face(0,3,4) and walk((1,2,3,0,4,5,6,1)) == 0, 'H == face(0,3,4) and walk((1,2,3,0,4,5,6,1)) == 0')
    expect(all(face(j,k,l)-face(i,k,l)+face(i,j,l)-face(i,j,k) == 0
               for i,j,k,l in product(range(7),repeat=4)), 'all(face(j,k,l)-face(i,k,l)+face(i,j,l)-face(i,j,k) == 0 for i,j,k,l in product(range(7...')
    stations.append(H)

octants = [(1,*s) for s in product((-1,1),repeat=3)]
def dot(v,w):
    return sum(x*y for x,y in zip(v,w))
mounts = [(Q(dot((a,b,c,d),r),4),Q(dot((-b,a,d,-c),r),4))
          for (a,b,c,d),r in product(octants,repeat=2)]
classes = [abs(a*a-b*b) + abs(2*a*b) for a,b in mounts]
expect(all((a*a-b*b)*(2*a*b) == 0 for a,b in mounts), 'all((a*a-b*b)*(2*a*b) == 0 for a,b in mounts)')
expect(Counter(classes) == {0:16,1:16,Q(1,2):32}, 'Counter(classes) == {0:16,1:16,Q(1,2):32}')

expect(745**2+144**2 == 756**2+65**2 == 575761, '745**2+144**2 == 756**2+65**2 == 575761')
def transfer(H):
    u = H/57
    return (1-u*u)/(1+u*u), -2*u/(1+u*u)
def radius(H):
    x,y = transfer(H)
    return abs((745*(756*y+65*x)-144*(756*x-65*y))/575761)
R = radius(stations[0])
expect(R == Q(19,181), 'R == Q(19,181)')
expect(radius(stations[-1]) == Q(6840,32761), 'radius(stations[-1]) == Q(6840,32761)')

def series(term, ratio, cap):
    total = 0
    for j in range(130):
        total += term
        term *= ratio(j)
    return total, total+term/(1-cap)
pl,ph = series(Q(3), lambda j: Q((2*j+1)**2,4*(2*j+2)*(2*j+3)),Q(1,4))
ll,lh = series(Q(16,9), lambda j: Q(64*(2*j+1),81*(2*j+3)),Q(64,81))
gl,gh = Q("14.134725139"),Q("14.134725145")
zl,zh = 51*pl/2-2*gh*lh,51*ph/2-2*gl*ll
def sinlo(x):
    return x-x**3/6+x**5/120-x**7/5040
def coherence(drift):
    x,y = zl+drift,zh+drift
    expect(0 < x < y < Q(1,2), '0 < x < y < Q(1,2)')
    return sinlo(x),sinlo(y)+y**9/362880
def root(x):
    scale = 10**13
    j = isqrt(x.numerator*scale**2//x.denominator)
    return Q(j,scale),Q(j+1,scale)
def bands(S,drift):
    kl,kh = coherence(drift)
    al,ah = root(1-kh)[0],root(1-kl)[1]
    bl,bh = root(1+kl)[0],root(1+kh)[1]
    dl,dh = root(Q(2))
    g = max(0,al*S-bh*R)/(4*dh),max(0,ah*S-bl*R)/(4*dl)
    h = max(0,al*R-bh*S/2)/(4*dh),max(0,ah*R-bl*S/2)/(4*dl)
    if drift == 0:
        expect(bh*(S+2*R) < al*(2*S+R), 'bh*(S+2*R) < al*(2*S+R)')
    return tuple((min(s/2,t),s/2,s) for s,t in zip(g,h))

floors = ((2129,2129,4259),(4388,4410,8821),(2079,6680,13360),(0,8936,17873))
for H,expected in zip(stations[1:],floors):
    S = radius(H)
    expect(R < S < 2*R, 'R < S < 2*R')
    for lo,hi,j in zip(*bands(S,Q(0)),expected):
        expect((lo == hi == 0) if j == 0 else (Q(j,10**6) < lo <= hi < Q(j+1,10**6)), '(lo == hi == 0) if j == 0 else (Q(j,10**6) < lo <= hi < Q(j+1,10**6))')
    print("H=%s: sharp nominal raw-error floors (1e-6) = %s" % (H,expected))
S = radius(stations[1])
critical = (S*S-R*R)/(S*S+R*R)
expect(S*S < 2*R*R, 'S*S < 2*R*R')
expect(coherence(Q(".2032406"))[1] < critical < coherence(Q(".2032409"))[0], 'coherence(Q(".2032406"))[1] < critical < coherence(Q(".2032409"))[0]')
lo,hi = bands(S,Q(".1"))
expect(Q(".00108321") < lo[0] <= hi[0] < Q(".00108323"), 'Q(".00108321") < lo[0] <= hi[0] < Q(".00108323")')
print("H=3/4: first zero-error overlap for 17-48 rows at drift in (0.2032406, 0.2032409)")

g = float((gl+gh)/2)
tau = -2*g*log(17)
k = abs(cos(tau))
S = radius(stations[-1])
kl,kh = coherence(Q(0))
W = S/2
expect((R*R-W*W)/(R*R+W*W) < kl, '(R*R-W*W)/(R*R+W*W) < kl')
def mv(k):
    return (1-k*k)*(R*R+W*W)/2, (1-k*k)*(R*R-W*W)/(2*k)
ml,vl = mv(kh)
mh,vh = mv(kl)
expect(0 < vl <= vh < ml, '0 < vl <= vh < ml')
ap,bp = root(ml+vl)[0],root(mh+vh)[1]
am,bm = root(ml-vh)[0],root(mh-vl)[1]
expect(Q(".103267") < (ap+am)/2 <= (bp+bm)/2 < Q(".103269"), 'Q(".103267") < (ap+am)/2 <= (bp+bm)/2 < Q(".103269")')
expect(Q(".017056") < (ap-bm)/2 <= (bp-am)/2 < Q(".017059"), 'Q(".017056") < (ap-bm)/2 <= (bp-am)/2 < Q(".017059")')
# Evaluate the raw projections at phases obtained from the intersection.
w = float(S/2)
m = (1-k*k)*(float(R)**2+w*w)/2
v = (1-k*k)*(float(R)**2-w*w)/(2*k)
x,y = (sqrt(m+v)+sqrt(m-v))/2,(sqrt(m+v)-sqrt(m-v))/2
sign = 1 if cos(tau) > 0 else -1
def angle(x,y):
    return atan2((x*cos(tau)-y)/sin(tau),x)
s1,s2 = (745+144j)/sqrt(575761),(756+65j)/sqrt(575761)
def raw(H,t):
    s = s2*complex(*transfer(H))
    phi = (t-phase((s*s-s1*s1)*exp(-0.5j*tau)))/2
    def project(a,b,z):
        return (float(a)*z.real+float(b)*z.imag)**2
    return [tuple(tuple(project(a,b,q*exp(1j*(phi+d))) for q in (s1,s))
                  for d in (-tau/4,tau/4)) for a,b in mounts]
def select(rows,c,n):
    mask = [i for i,gain in enumerate(classes) if gain == 0]
    return [rows[i] for i in mask+[i for i,gain in enumerate(classes) if gain == c][:n]]
def report(rows):
    return [tuple(abs(b-a) for a,b in pair) for pair in rows]
def distance(A,B):
    return max(abs(a-b) for l,r in zip(A,B) for a,b in zip(l,r))
A = select(raw(stations[0],angle(x,-sign*y)),1,16)
B = select(raw(stations[-1],angle(x,sign*y)+pi/2),Q(1,2),16)
expect(len(A) == len(B) == 32 and distance(report(A),report(B)) < 2e-14, 'len(A) == len(B) == 32 and distance(report(A),report(B)) < 2e-14')
print("32-row raw replay: %d blind, %d copies near (%.9f, %.9f)" %
      (16,16,*report(A)[-1]))
major = -tau/2+(pi/2 if sign < 0 else 0)
A = select(raw(stations[0],major+pi/2),Q(1,2),17)
B = select(raw(stations[-1],major+pi),Q(1,2),17)
idealA,idealB = report(A),report(B)
target = [tuple((a+b)/2 for a,b in zip(l,r)) for l,r in zip(idealA,idealB)]
def move(rows):
    biggest = 0
    for pair,goal in zip(rows,target):
        for (a,b),t in zip(pair,goal):
            error = (t*(1 if b >= a else -1)-(b-a))/2
            biggest = max(biggest,abs(error))
            expect(abs(abs((b+error)-(a-error))-t) < 2e-14, 'abs(abs((b+error)-(a-error))-t) < 2e-14')
    return biggest
error = max(move(A),move(B))
expect(len(A) == len(B) == 33, 'len(A) == len(B) == 33')
expect(0.008936 < error < 0.008937, '0.008936 < error < 0.008937')
expect(abs(error-distance(idealA,idealB)/4) < 2e-14, 'abs(error-distance(idealA,idealB)/4) < 2e-14')
print("33-row raw replay: common midpoint at epsilon=%.12f" % error)

def hamilton(p, q):
    s, x, y, z = p
    t, u, v, w = q
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v, s*v-x*w+y*t+z*u, s*w+x*v-y*u+z*t)

# Example in the book: L = (1+i+j+k)/2, R = (1-i-j+k)/2 (integer numerators, divided by 2 each).
Lx, Rx = (1, 1, 1, 1), (1, -1, -1, 1)
Rbar = (Rx[0], -Rx[1], -Rx[2], -Rx[3])
raw = (Q(hamilton(hamilton(Lx, (1, 0, 0, 0)), Rbar)[0], 4), Q(hamilton(hamilton(Lx, (0, 1, 0, 0)), Rbar)[0], 4))
expect(raw == (0, -1), 'example address: raw coefficients (a, b) = (L.R, (Li).R) = (0, -1)')
expect((raw[0]**2-raw[1]**2, 2*raw[0]*raw[1]) == (-1, 0), 'example address: squared-contrast coefficients (-1, 0)')
expect(all(Q(hamilton(hamilton(l, (1, 0, 0, 0)), (r[0], -r[1], -r[2], -r[3]))[0], 4) == Q(dot(l, r), 4)
           for l, r in product(octants, repeat=2)), 'Re(L q conj R) at q = 1 is the dot product L.R')

finish()
