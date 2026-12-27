"""Interval certificate for two-height-shared-clock.md (Section 30.6.3 of the book).

Shared-clock example at the first two positive zero ordinates with p = 2.  If the closed bridge and the
full defect H = 3 gave the same unlabelled report, then for some pair of address cells with equal
orientation signs the phase congruence of the note would hold modulo pi/4.  The program checks, in
outward-rounded fixed-point interval arithmetic (pi from Machin's formula, atan and log 2 from series
with explicit remainders), that every one of the 1024 sign systems violates such a congruence for all
0 < A <= 32761/129600 and every ordinate gap in [6.887, 6.888].

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/two-height-clock-certificate.py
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
from itertools import product, combinations
from math import isqrt
from functools import lru_cache

# Closed fixed-point intervals, outward rounded.
S=1<<64
def I(x):
    v=F(x)*S
    return v.numerator//v.denominator, -(-v.numerator//v.denominator)
def plus(a,b): return a[0]+b[0],a[1]+b[1]
def minus(a): return -a[1],-a[0]
def sub(a,b): return plus(a,minus(b))
def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p)//S,-(-max(p)//S)
def scale(a,x): return mul(a,I(x))
def div(a,b):
    expect(b[0]>0, 'b[0]>0')
    return mul(a,(S*S//b[1],-(-S*S//b[0])))
def sqrt(a):
    expect(a[1]>=0, 'a[1]>=0')
    return isqrt(max(0,a[0])*S),isqrt(a[1]*S)+1
def addall(items):
    result=I(0)
    for item in items: result=plus(result,item)
    return result
def small_atan(a):
    expect(max(abs(a[0]),abs(a[1]))<=S//2, 'max(abs(a[0]),abs(a[1]))<=S//2')
    a2=mul(a,a)
    term=a
    out=I(0)
    for k in range(25):
        out=plus(out,scale(term,F((-1)**k,2*k+1)))
        term=mul(term,a2)
    # Alternating-series remainder <= 2^-51/51.
    return plus(out,(-161,161))
pi=sub(scale(small_atan(I(F(1,5))),16),scale(small_atan(I(F(1,239))),4))
quarter=scale(pi,F(1,4))
@lru_cache(maxsize=32768)
def atan_point(x):
    if x<0: return minus(atan_point(-x))
    if x>S: return sub(scale(pi,F(1,2)),atan(div(I(1),(x,x))))
    if x>S//2:
        return plus(quarter,small_atan(div(sub((x,x),I(1)),plus((x,x),I(1)))))
    return small_atan((x,x))
def atan(a): return atan_point(a[0])[0],atan_point(a[1])[1]
log=sum(F(2,(2*k+1)*3**(2*k+1)) for k in range(25))
delta=mul((I(F(6887,1000))[0],I(F(6888,1000))[1]),(I(log)[0],I(log+F(3,3**51))[1]))

# Angle relative to the common doubled first spin.
r=F(19,180)
r3=2*r/(1-r*r)
tanhalf=(r,r3)
c=tuple((1-r*r)/(1+r*r) for r in tanhalf)
sine=tuple(-2*r/(1+r*r) for r in tanhalf)
expect(c==(F(32039,32761),F(979711921,1073283121)), 'c==(F(32039,32761),F(979711921,1073283121))')
grid=list(product(range(2),repeat=2))
pairs=list(combinations(range(4),2))
bmax=1/(2*(1+c[0]))
cases=list(product(product((-1,1),repeat=4),product((-1,1),repeat=2),product((-1,1),repeat=4)))

def bank(A,derivative=False):
    ans={}
    for h,j,arm,neg in product(range(2),range(2),(-1,1),range(2)):
        k=1+(2*j-1)*c[1-h]
        root=sqrt(sub(I(1),scale(A,2*k)))
        t=tanhalf[h]
        a=minus(atan(I(t)))
        t=-t
        if neg:
            a=plus(a,scale(pi,F(1,2)))
            t=1/(-t)
        phi=plus(a,atan(scale(root,-arm*t)))
        rate=None
        if derivative:
            u=sub(I(1),scale(A,k*(1+(2*neg-1)*c[h])))
            rate=div(I(arm*k*sine[h]*(-1)**neg/2),mul(root,u))
        ans[h,j,arm,neg]=phi,rate
    return ans

def surviving(A,systems,near=False):
    a=bank(A,near)
    out=[]
    for arms,(e,f),eps in systems:
        U=[a[0,t,arms[t],s] for s,t in grid]
        V=[a[1,s,arms[2+s],t] for s,t in grid]
        good=True
        for i,j in pairs:
            if eps[i]!=eps[j]: continue
            v=eps[i]
            si,ti=grid[i]
            sj,tj=grid[j]
            n=e*(ti-tj)-v*f*(si-sj)
            phase=addall((sub(U[i][0],U[j][0]),scale(sub(V[i][0],V[j][0]),-v),scale(delta,n)))
            x=div(phase,quarter)
            low=-(-x[0]//S)
            high=x[1]//S
            if low>high:
                good=False
                break
            if near and n==0 and low==high:
                b0=int(arms[ti]==-1)-int(arms[tj]==-1)
                b1=int(arms[2+si]==-1)-int(arms[2+sj]==-1)
                if b0-2*v*b1==0:
                    slope=sub(sub(U[i][1],U[j][1]),scale(sub(V[i][1],V[j][1]),v))
                    if slope[0]>0 or slope[1]<0:
                        good=False
                        break
        if good: out.append((arms,(e,f),eps))
    return out
edge=F(1,1024)
small=surviving((0,I(edge)[1]),cases,True)
print("small-A surviving systems",len(small),"of",len(cases))
expect(not small, 'not small')
todo=[(edge,bmax,cases,0)]
boxes=0
maxdepth=0
while todo:
    l,h,systems,depth=todo.pop()
    boxes+=1
    maxdepth=max(maxdepth,depth)
    rem=surviving((I(l)[0],I(h)[1]),systems)
    if rem:
        expect(depth<25, 'depth<25')
        m=(l+h)/2
        todo.extend(((l,m,rem,depth+1),(m,h,rem,depth+1)))
print("phase interval boxes",boxes,"maximum depth",maxdepth,"surviving systems",0)
print("endpoint cosine gap",c[0]-c[1],"gain-product bound",bmax)

expect(bmax == F(32761, 129600), 'gain-product bound A <= 32761/129600')

finish()
