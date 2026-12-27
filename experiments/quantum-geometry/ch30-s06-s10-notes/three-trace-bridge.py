"""Replay for three-trace-bridge.md (Section 30.6.3 of the book, three traces read the bridge defect).

Three zero ordinates near 40.918719012, 52.970321478 and 65.112544048 are certified by sign changes of
the completed zeta function on the critical line (Euler-transformed eta series with an explicit tail
bound, interval arithmetic).  The program encloses the covariance of the two clock columns over the
whole enclosures, checks the address families (16 dark, 16 axial, 32 diagonal), the bridge cochains,
the closure collision at one address for the first and last settings of the 32-setting menu, the
exact report distance and replacement cutoff for menus of 1 to 32 settings, and the constants of the
noise bound.

Needs mpmath (1.3.0 was used).  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/three-trace-bridge.py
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
from fractions import Fraction as F
from itertools import product
from mpmath import mp, iv

mp.dps = iv.dps = 55
centres = ("40.918719012", "52.970321478", "65.112544048")
def completed_sign(t):
    s = iv.mpc("0.5", t)
    depth = 224
    # Euler transform of eta; its integral tail bound appears below.
    row = [iv.exp(-s * iv.ln(j)) for j in range(1, depth + 1)]
    eta = 0
    for k in range(depth):
        eta += row[0] / 2**(k+1)
        row = [a-b for a,b in zip(row, row[1:])]
    p = iv.pi * t
    tail = iv.sqrt((iv.exp(p) + iv.exp(-p))/2) / 2**depth
    factor = iv.gamma(s/2)*iv.exp(-s*iv.ln(iv.pi)/2)/(1-iv.exp((1-s)*iv.ln(2)))
    value, error = (factor*eta).real, abs(factor)*tail
    expect(value > error or value < -error, 'value > error or value < -error')
    return "+" if value > error else "-"

rad = iv.mpf("0.000000003")
windows = [(iv.mpf(c)-rad, iv.mpf(c)+rad) for c in centres]
signs = [completed_sign(a)+completed_sign(b) for a,b in windows]
expect(all(a != b for a,b in signs), 'all(a != b for a,b in signs)')
print("Completed zeta signs:", " ".join(signs))
heights = [iv.mpf([a.a,b.b]) for a,b in windows]
def center(v):
    return [x-sum(v)/len(v) for x in v]
def dot(u,v):
    return sum(a*b for a,b in zip(u,v))
def cov(h, ctx):
    return (
        center([ctx.cos(t*ctx.ln(2)) for t in h]),
        center([-ctx.sin(t*ctx.ln(2)) for t in h]))
u,v = cov(heights, iv)
a,b,d = dot(u,u)/3, dot(u,v)/3, dot(v,v)/3
spread = iv.sqrt((a-d)**2 + (2*b)**2)
L,M = (a+d-spread)/2, (a+d+spread)/2
K = iv.sqrt(L*M)
sigma = iv.mpf(41)/40
expect(L > iv.mpf("0.48869758") and L < iv.mpf("0.48869767"), 'L > iv.mpf("0.48869758") and L < iv.mpf("0.48869767")')
expect(M > iv.mpf("0.51117337") and M < iv.mpf("0.51117347"), 'M > iv.mpf("0.51117337") and M < iv.mpf("0.51117347")')
expect(L < M and iv.sqrt(M/L) < sigma, 'L < M and iv.sqrt(M/L) < sigma')
expect((M-L)/(2*K) < iv.mpf("0.023") and (M+L)/(2*K) < iv.mpf("1.001"), '(M-L)/(2*K) < iv.mpf("0.023") and (M+L)/(2*K) < iv.mpf("1.001")')
print("Certified covariance: 0.48869758 < L < 0.48869767; 0.51117337 < M < 0.51117347")
A = 2*iv.atan2(19,180)
tau = iv.mpf(1)/59
x = tau/iv.sqrt(L)
expect(2*iv.atan2(x,iv.sqrt(1-x*x)) < iv.mpf("2.9")*tau, '2*iv.atan2(x,iv.sqrt(1-x*x)) < iv.mpf("2.9")*tau')
expect(iv.pi/4/sigma > iv.mpf("0.76"), 'iv.pi/4/sigma > iv.mpf("0.76")')
expect(1/iv.sin(iv.mpf("0.76"))**2 < iv.mpf("2.2"), '1/iv.sin(iv.mpf("0.76"))**2 < iv.mpf("2.2")')
expect(sigma*(iv.atan2(2,1)+A)+iv.mpf("2.9")*tau < iv.pi/2, 'sigma*(iv.atan2(2,1)+A)+iv.mpf("2.9")*tau < iv.pi/2')
expect(sigma*A < iv.atan2(1,4) and A < iv.mpf(19)/90, 'sigma*A < iv.atan2(1,4) and A < iv.mpf(19)/90')
expect(iv.sin(A)/iv.cos(A) < iv.mpf("0.22"), 'iv.sin(A)/iv.cos(A) < iv.mpf("0.22")')
expect(1/sigma-iv.mpf("0.023")*iv.mpf("0.22") > iv.mpf("0.95"), '1/sigma-iv.mpf("0.023")*iv.mpf("0.22") > iv.mpf("0.95")')

potential = (0,1,2,2,-1,0,1)
rim = (1,2,3,4,5,6,1)
for keep in (F(1),F(3,4),F(1,2),F(1,4),F(0)):
    def edge(x,y):
        jump = potential[y]-potential[x]
        return keep*jump if {x,y} == {3,4} else jump
    def face(x,y,z):
        return edge(y,z)-edge(x,z)+edge(x,y)
    expect(sum(edge(x,y) for x,y in zip(rim,rim[1:])) == face(0,3,4) == 3*(1-keep), 'sum(edge(x,y) for x,y in zip(rim,rim[1:])) == face(0,3,4) == 3*(1-keep)')
    expect(edge(3,0)+edge(0,4) == -3, 'edge(3,0)+edge(0,4) == -3')
    expect(all(face(y,z,w)-face(x,z,w)+face(x,y,w)-face(x,y,z)==0
               for x,y,z,w in product(range(7),repeat=4)), 'all(face(y,z,w)-face(x,z,w)+face(x,y,w)-face(x,y,z)==0 for x,y,z,w in product(range(7),...')

print("Bridge stations: loop and face agree; 12005 iterated coboundaries vanish")

def times_i(q):
    a,b,c,d = q
    return -b,a,d,-c
rows = [(dot(l,r),dot(times_i(l),r))
        for l,r in product([(1,)+s for s in product((-1,1),repeat=3)],repeat=2)]
def family(row):
    a,b = row
    return -1 if not (a or b) else int(a*a==b*b)
expect(all(a*b==0 or a*a==b*b for a,b in rows), 'all(a*b==0 or a*a==b*b for a,b in rows)')
counts = Counter(map(family,rows))
expect(counts == {-1:16,0:16,1:32}, 'counts == {-1:16,0:16,1:32}')
print("Dark, axial, diagonal:", *(counts[i] for i in (-1,0,1)))

roots = [mp.findroot(mp.siegelz,mp.mpf(c)) for c in centres]
expect(all(abs(t-mp.mpf(c)) < mp.mpf("0.000000003") for t,c in zip(roots,centres)), 'all(abs(t-mp.mpf(c)) < mp.mpf("0.000000003") for t,c in zip(roots,centres))')
u,v = cov(roots,mp)
axis = mp.atan2(2*dot(u,v),dot(u,u)-dot(v,v))/2
clocks = [mp.exp(mp.j*t*mp.ln(2)/2) for t in roots]
q1,q2 = (745+144*mp.j)/mp.sqrt(575761),(756+65*mp.j)/mp.sqrt(575761)
betas = [mp.atan2(1,mp.mpf(1)/2+mp.mpf(j)/62) for j in range(32)]

def block(row,beta,H,origin,gains=(1,1,1)):
    if family(row) == -1:
        return ()
    a,b = row
    cayley = (57+mp.j*H)/(57-mp.j*H)
    spins = (q1,q1*mp.exp(mp.j*beta/2),q2*cayley**2)
    phase = mp.exp(mp.j*origin)
    traces = []
    for j,spin in enumerate(spins):
        z = [clock*phase*spin for clock in clocks]
        v = center([gains[j]*((a*s.real+b*s.imag)/4)**2 + j for s in z])
        traces.append([x/mp.sqrt(dot(v,v)) for x in v])
    r,s,t = [dot(traces[i],traces[j]) for i,j in ((0,1),(0,2),(1,2))]
    return abs(r),abs(s),mp.sign(r*s)*t

def equal(a,b):
    return all(abs(x-y) < mp.mpf("1e-40") for x,y in zip(a,b))

row = next(row for row in rows if family(row)==1)
origin = (axis-mp.pi/2)/2 - mp.arg(q1)
def witness(j):
    beta = betas[j]
    other = origin-beta/2
    closed = block(row,beta,0,origin)
    H = mp.findroot(lambda h: block(row,beta,h,other)[1]-closed[1],
                    (0,mp.mpf("0.15")))
    expect(0 < H < mp.mpf("0.1"), '0 < H < mp.mpf("0.1")')
    expect(equal(closed,block(row,beta,H,other)), 'equal(closed,block(row,beta,H,other))')
    return H,other
witnesses = [witness(j) for j in range(32)]
H,other = witnesses[0]
expect(equal(block(row,betas[0],0,origin),block(row,betas[0],0,origin,(-2,3,-5))), 'equal(block(row,betas[0],0,origin),block(row,betas[0],0,origin,(-2,3,-5)))')
def closed_form(beta):
    # C = diag(M, L) in principal coordinates; the closed fit sits at the M axis.
    trace, gap = dot(u,u)+dot(v,v), mp.sqrt((dot(u,u)-dot(v,v))**2+4*dot(u,v)**2)
    big, small = (trace+gap)/6, (trace-gap)/6
    angle = 2*mp.atan2(19,180)
    T = -mp.tan(angle)
    T1 = T*(big*mp.cos(beta)**2+small*mp.sin(beta)**2)/(big-T*(big-small)*mp.sin(beta)*mp.cos(beta))
    return 57*mp.tan((mp.atan(T1)+angle)/8)
expect(all(abs(closed_form(betas[j])-witnesses[j][0]) < mp.mpf("1e-40") for j in range(32)),
       "the closed form for H' gives the collision defect at all 32 settings")
print("Closure collision H at first and last settings:", mp.nstr(H,13),mp.nstr(witnesses[-1][0],13))

results = []
for k in range(1,33):
    used = Counter()
    left,right = [],[]
    for row in rows:
        f = family(row)
        beta = betas[used[f]%k]
        used[f] += 1
        left.append(block(row,beta,0,origin))
        right.append(block(row,beta,H,other))
    diff = [i for i,(a,b) in enumerate(zip(left,right)) if not equal(a,b)]
    distance = len(diff)
    expect(distance == 48-(31+k)//k, 'distance == 48-(31+k)//k')
    mixed = left.copy()
    for i in diff[:distance//2]:
        mixed[i] = right[i]
    expect(max(sum(not equal(a,b) for a,b in zip(mixed,fit)) for fit in (left,right)) == (distance+1)//2, 'max(sum(not equal(a,b) for a,b in zip(mixed,fit)) for fit in (left,right)) == (distance...')
    if k in (1,2,3,4,8,16,31,32):
        results.append((k,distance,(distance-1)//2))
print("Direct Pearson menus (settings, distance, cutoff):",results)

scale = F(57**2+9,8*57)
pair = F(29,5)
D = F(11,5)*pair
dq,db = 124*D,125*D
same = scale*F(41,40)*(pair+F(11,50)*(dq+F(11,50)*db)/F(19,20)**2)
opposite = scale*F(1001,1000)*2*F(17,16)*pair
bias = scale*F(1,20)*F(19,90)
expect(same < 3500 and opposite < 90 and scale*pair < 42 and bias < F(76,1000), 'same < 3500 and opposite < 90 and scale*pair < 42 and bias < F(76,1000)')
print("Noise bounds:", *(f"{float(x):.9f}" for x in (same,opposite,scale*pair,bias)))

expect(abs(H - mp.mpf("0.0565182")) < mp.mpf("5e-8"), "closure collides with H' = 0.0565182... at the first setting")
expect(results[0] == (1, 16, 7) and results[-1] == (32, 47, 23), 'one setting: cutoff 7; 32 settings: distance 47, cutoff 23')

finish()
