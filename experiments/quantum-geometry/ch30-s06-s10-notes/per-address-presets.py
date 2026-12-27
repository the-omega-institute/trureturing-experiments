"""Replay for per-address-presets.md (Section 30.6.3 of the book, one shared height with presets).

The 64 addresses split into classes with a^2 + b^2 = 0, 8, 16 (16, 32, 16 addresses).  Calibrated
presets turn the sorted 64-entry report into the two squared radii A = |v0|^2 and B = |v1|^2.  The
program builds the classes from exact Hamilton products, applies the presets to both arms, checks the
read-out formulas for A and B on 80 sweeps (five bridge stations, four origins, four weights), checks
that (1-A)/(1-B) depends on H alone and increases with H, the closure and H = 3/4 ratios, the score
margin under raw errors up to 1e-6 of the gain, the independent-draw mean, the bridge cochains and the
rational enclosure used for the population calibration.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/per-address-presets.py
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
from itertools import combinations, product
from math import isqrt

sign = ((1,1,1,1),(1,-1,1,-1),(1,-1,-1,1),(1,1,-1,-1))
def mul(a,b):
    return tuple(sum(sign[j][j^k]*a[j]*b[j^k] for j in range(4))
                 for k in range(4))
def bar(a):
    return (a[0],-a[1],-a[2],-a[3])
def plane(x,y=0):
    return (F(x),F(y),0,0)
one, i = plane(1), plane(0,1)
Q, P = plane(745,144), plane(756,65)
N = mul(Q,bar(Q))[0]
expect(mul(P,bar(P))[0] == N == 575761, 'mul(P,bar(P))[0] == N == 575761')
roots = (one,plane(1,1),i,plane(1,-1))
gates = [(F(1,2),*(F(s,2) for s in v))
         for v in product((-1,1), repeat=3)]
def aperture(l,q,r):
    return mul(mul(l,q),r)[0]
hist, rows = Counter(), []
for l,right in product(gates,repeat=2):
    r = bar(right)
    a,b = 4*aperture(l,one,r),4*aperture(l,i,r)
    n = a*a+b*b
    j = hist[n]%4
    hist[n] += 1
    if n == 0:
        rows.append((l,r,0,0))
        continue
    phase = ((a*a-b*b)/n,-2*a*b/n)
    native = ((1,0),(0,1),(-1,0),(0,-1)).index(phase)
    rows.append((l,r,n,(j-native)%4))
expect(hist == {0:16,8:32,16:16}, 'hist == {0:16,8:32,16:16}')

def arm(l,q,r,j):
    p = roots[j%4]
    return aperture(l,mul(q,p),r)**2/(N*mul(p,bar(p))[0])
def measure(q,p,w):
    return sorted(w*arm(l,q,r,j)+(1-w)*arm(l,p,r,j+(n==16))
                  for l,r,n,j in rows)
def read(raw):
    s = sorted(raw)
    v = [a-s[0] for a in s]
    s = [16*a/sum(v) for a in v]
    B = sum(max(0,min(1,2*a-1))**2 for a in s[-8:])/4
    return 7-sum(a*a for a in s)+2*B,1-B
def bridge(h):
    return plane((57**2-h*h)/(57**2+h*h),-114*h/(57**2+h*h))
def square(q):
    return mul(q,q)
def phase(q,p):
    return square(mul(q,bar(p)))[:2]
def score(d,k):
    return (1-k*s0)*d[0]-(1-k*c0)*d[1]

c0,s0 = (a/N**2 for a in phase(Q,P))
origins = (one,i,plane(F(5,13),F(12,13)),plane(F(8,17),F(-15,17)))
weights = (F(1,4),F(2,5),F(1,2),F(3,4))
ratios, gaps = {}, []
sweeps = 0
for h in map(F, ("0","3/4","5/4","9/4","3")):
    target = mul(P,bridge(h))
    for origin,w in product(origins,weights):
        q,p = mul(origin,Q),mul(origin,target)
        clean = measure(q,p,w)
        expect(len(clean)==64 and clean[0]==0 and sum(clean)==16, 'len(clean)==64 and clean[0]==0 and sum(clean)==16')
        d = read([5*x-F(7,19) for x in reversed(clean)])
        c,s = (a/N**2 for a in phase(q,p))
        mu = 2*w*(1-w)
        expect(d == (mu*(1-c),mu*(1-s)), 'd == (mu*(1-c),mu*(1-s))')
        v = 2*d[0]*d[1]
        recovered = sum(d)+F(isqrt(v.numerator),isqrt(v.denominator))
        expect(recovered==mu, 'recovered==mu')
        ratio = d[0]/d[1]
        expect(ratios.setdefault(h,ratio) == ratio, 'ratios.setdefault(h,ratio) == ratio')
        eta = F(1,10**6)
        dirty = read([5*(x+(-1)**j*eta)-F(7,19)
                      for j,x in enumerate(reversed(clean))])
        expect(abs(score(dirty,1)-score(d,1))<390*eta, 'abs(score(dirty,1)-score(d,1))<390*eta')
        if h==0:
            expect(score(d,1)==0, 'score(d,1)==0')
        if h==F(3,4):
            gaps.append(score(d,1))
        sweeps += 1
expect(list(ratios.values())==sorted(set(ratios.values())), 'list(ratios.values())==sorted(set(ratios.values()))')
signal = min(gaps)
expect(signal-2*390*eta>F(33,10000), 'signal-2*390*eta>F(33,10000)')

# Check the independent-draw mean for a separate exact phase fixture.
h = F(3,4)
p = mul(P,bridge(h))
m = tuple(sum(square(o)[j] for o in origins)/len(origins)
          for j in range(4))
k = mul(m,bar(m))[0]
c,s = (a/N**2 for a in phase(Q,p))
mean = [sum(d[j] for d in (read(measure(mul(a,Q),mul(b,p),F(1,4)))
                           for a,b in product(origins,repeat=2)))/16
        for j in (0,1)]
expect(mean==[F(3,8)*(1-k*c),F(3,8)*(1-k*s)], 'mean==[F(3,8)*(1-k*c),F(3,8)*(1-k*s)]')

# Bridge cochains from vertex potentials and one oriented edge change.
f = (0,1,2,2,-1,0,1)
for h in map(F, ("0","3/4","3/2","9/4","3")):
    def e(a,b):
        return f[b]-f[a]+h*((a,b)==(3,4))-h*((a,b)==(4,3))
    def d1(a,b,c):
        return e(a,b)+e(b,c)-e(a,c)
    rim = tuple(range(1,7))
    expect(sum(e(a,b) for a,b in zip(rim,rim[1:]+rim[:1]))==d1(0,3,4)==h, 'sum(e(a,b) for a,b in zip(rim,rim[1:]+rim[:1]))==d1(0,3,4)==h')
    expect(all(d1(b,c,d)-d1(a,c,d)+d1(a,b,d)-d1(a,b,c)==0
               for a,b,c,d in combinations(range(7),4)), 'all(d1(b,c,d)-d1(a,c,d)+d1(a,b,d)-d1(a,b,c)==0 for a,b,c,d in combinations(range(7),4))')

# Enclose pi and logarithms rationally, with outward-rounded decimals.
def atan_partial(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
def logs(x,n=32):
    t=(x-1)/(x+1)
    lower=2*sum(t**(2*j+1)/(2*j+1) for j in range(n))
    return lower,lower+2*t**(2*n+1)/((2*n+1)*(1-t*t))
a,b=F(1,5),F(1,239)
p_lo=16*atan_partial(a,12)-4*atan_partial(b,11)
p_hi=16*atan_partial(a,11)-4*atan_partial(b,12)
l,u=logs(F(2))
T=2**64
expect(64*u<45<F(8,3)**4, '64*u<45<F(8,3)**4')
expect(F("0.1038")*45+F("0.2573")*4+F("9.3675")<16, 'F("0.1038")*45+F("0.2573")*4+F("9.3675")<16')
expect(64*u+logs(F(6))[1]<47 and 65*u<46 and l>F(2,3), '64*u+logs(F(6))[1]<47 and 65*u<46 and l>F(2,3)')
err=2*p_hi*10**6*(2*47**2+69)/T
d_lo=64*l-logs(2*p_hi)[1]-1-32*p_hi/T
d_hi=64*u-logs(2*p_lo)[0]-1+32*p_hi/T
expect(l>err and d_lo>0, 'l>err and d_lo>0')
lo,hi=(l-err)**2/(2*d_hi**2),(u+err)**2/(2*d_lo**2)
lo_out,hi_out=F("0.00013932598748"),F("0.00013932598875")
expect(lo_out<lo<hi<hi_out, 'lo_out<lo<hi<hi_out')
k_star=F("0.000139325988")
delta=max(k_star-lo_out,hi_out-k_star)
expect(delta<F(1,10**10), 'delta<F(1,10**10)')
margin=lo_out*signal-2*(560*F(1,10**10)+F(1,10**10))
expect(margin>F("0.000000456"), 'margin>F("0.000000456")')
print("Hamilton sweeps",sweeps,"address classes",*(hist[n] for n in (0,8,16)))
print("Closure and H=3/4 deficit ratios",ratios[0],ratios[F(3,4)])
print("Clean closure-score gap",signal)
print("Certified k enclosure","0.00013932598748","0.00013932598875")
print("Corrected population score gap > 0.000000456")

expect(ratios[F(0)] == F(722, 25921), 'closure ratio (1-A)/(1-B) = 722/25921')
expect(ratios[F(3, 4)] == F(37584594450, 809148823729), 'H = 3/4 ratio 37584594450/809148823729')

finish()
