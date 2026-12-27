"""Direct replay for two-height-shared-clock.md (Section 30.6.3 of the book).

The program derives the 64 aperture coefficient rows from Hamilton multiplication, checks the eight
readings per right gate, the four squared radii at A = 1/4, the even moments of orders 2 to 14 against
the Fourier formula, the bridge cochain identities, and builds the collision that appears when the two
scans may use independent phase origins.  Ordinates 14.134725 and 21.022040 lie inside the enclosures
[14.134724, 14.134726] and [21.022039, 21.022041] used by the certificate.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/two-height-clock-replay.py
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
from itertools import product
from fractions import Fraction as F
from math import sqrt, exp, log, comb
import cmath

def ham(x,y):
    a,b,c,d=x
    w,i,j,k=y
    return (a*w-b*i-c*j-d*k,a*i+b*w+c*k-d*j,a*j-b*k+c*w+d*i,a*k+b*j-c*i+d*w)
def star(x): return (x[0],-x[1],-x[2],-x[3])
def gate(s): return (F(1,2),*(F(a,2) for a in s))
one=(1,0,0,0)
ii=(0,1,0,0)
def coeff(L,R):
    a,b=(ham(ham(L,q),star(R))[0] for q in (one,ii))
    return (4*a*a,4*b*b,8*a*b)
signs=list(product((-1,1),repeat=3))
rows=0
for d,e,f in signs:
    R=gate((d,e,f))
    observed=Counter()
    for a,b,c in signs:
        L=gate((a,b,c))
        L2=tuple(-a*x for x in ham(L,ii)) if d==1 else L
        expect(L2[0]==F(1,2) and all(abs(x)==F(1,2) for x in L2), 'L2[0]==F(1,2) and all(abs(x)==F(1,2) for x in L2)')
        observed[coeff(L,R),coeff(L2,R)]+=1
        rows+=1
    expected=Counter({((0,0,0),(0,0,0)):2})
    for h in (-1,1):
        expected[((2+2*h,2-2*h,0),(2-2*d*h,2+2*d*h,0))]+=1
        expected[((1,1,2*h),(1,1,-2*d*h))]+=2
    expect(observed==expected, 'observed==expected')
print("Exact aperture coefficient rows",rows)
q1=complex(745,144)/sqrt(575761)
q2=complex(756,65)/sqrt(575761)
expect((F(756*745+65*144,575761),F(65*745-756*144,575761))==(F(180,181),-F(19,181)), '(F(756*745+65*144,575761),F(65*745-756*144,575761))==(F(180,181),-F(19,181))')
c0=F(32039,32761)
c3=2*c0*c0-1
A=F(1,4)
u=sorted(1-A*(1+s*c0)*(1+t*c3) for s,t in product((-1,1),repeat=2))
print("A=1/4 ordered squared radii",*(format(float(v),".12f") for v in u))
def direct(H,cross,mounting=(0.23,0.23)):
    values=[]
    vectors=[]
    for idx,gamma in enumerate((14.134725,21.022040)):
        a=float(A*(1+(2*idx-1)*cross))
        w=(1+sqrt(1-2*a))/2
        clock=cmath.exp(1j*(mounting[idx]+gamma*log(2)/2))
        a1=q1*clock
        a2=q2*clock*(57-1j*H)/(57+1j*H)
        vectors.extend(w*a1*a1-d*(1-w)*a2*a2 for d in (-1,1))
        for d,e,f in signs:
            offset=cmath.exp(1j*(2*(e==1)+(f==1))*cmath.pi/8)
            R=gate((d,e,f))
            for a,b,c in signs:
                L=gate((a,b,c))
                L2=tuple(-a*x for x in ham(L,ii)) if d==1 else L
                def read(L,q):
                    q=q*offset
                    return ham(ham(L,(q.real,q.imag,0,0)),star(R))[0]**2
                values.append(w*read(L,a1)+(1-w)*read(L2,a2))
    p=[2*x-1 for x in sorted(values)[-16:]]
    expect(abs(min(values))<1e-14 and abs(sum(values)/128-0.25)<1e-14, 'abs(min(values))<1e-14 and abs(sum(values)/128-0.25)<1e-14')
    expect(max(abs(a-b) for a,b in zip(sorted(abs(v)**2 for v in vectors),u))<1e-14, 'max(abs(a-b) for a,b in zip(sorted(abs(v)**2 for v in vectors),u))<1e-14')
    for k in range(1,8):
        predicted=4*comb(2*k,k)*sum(abs(v)**(2*k) for v in vectors)/4**k
        if k>=4:
            predicted+=8*comb(2*k,k-4)*sum(abs(v)**(2*k-8)*(v**8).real for v in vectors)/4**k
        expect(abs(sum(x**(2*k) for x in p)-predicted)<1e-12, 'abs(sum(x**(2*k) for x in p)-predicted)<1e-12')
    return sorted(values)
x,y=direct(0,c3),direct(3,c0)
print("Direct 128-row endpoint example max sorted gap",format(max(abs(a-b) for a,b in zip(x,y)),".12f"))
potential=(0,1,2,2,-1,0,1)
for lam in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
    def edge(a,b): return (potential[b]-potential[a])*(lam if {a,b}=={3,4} else 1)
    expect(sum(edge(a,b) for a,b in zip((1,2,3,4,5,6),(2,3,4,5,6,1)))==edge(0,3)+edge(3,4)+edge(4,0)==3*(1-lam), 'sum(edge(a,b) for a,b in zip((1,2,3,4,5,6),(2,3,4,5,6,1)))==edge(0,3)+edge(3,4)+edge(4,...')
    expect(edge(3,0)+edge(0,4)==-3, 'edge(3,0)+edge(0,4)==-3')
print("Bridge stations checked",5)

def vec(H,cross,j,neg):
    a=float(A*(1+(2*j-1)*cross))
    w=(1+sqrt(1-2*a))/2
    z=(q2/q1*(57-1j*H)/(57+1j*H))**2
    return w+(-1)**neg*(1-w)*z
alpha=[cmath.phase(vec(0,c3,t,s)) for s,t in product(range(2),repeat=2)]
beta=[cmath.phase(vec(3,c0,s,t)) for s,t in product(range(2),repeat=2)]
k=[b-a for a,b in zip(alpha,beta)]
k[3]=-beta[3]-alpha[3]
y0=(k[3]-k[1]-k[0]+k[2])/2
xs=(y0+k[0],y0+k[1])
ys=(y0,y0+k[0]-k[2])
def phases(target):
    return tuple((t-cmath.phase(q1*q1)-gamma*log(2))/2 for t,gamma in zip(target,(14.134725,21.022040)))
one=direct(0,c3,phases(xs))
two=direct(3,c0,phases(ys))
gap=max(abs(a-b) for a,b in zip(one,two))
expect(gap<1e-14, 'gap<1e-14')
print("Independent origins collision to 13 decimals",format(gap,".13f"))

expect([round(float(x), 6) for x in u] == [0.05413, 0.956889, 0.989461, 0.99952], 'A = 1/4 squared radii 0.054130, 0.956889, 0.989461, 0.999520')
expect(c3 == F(979711921, 1073283121), 'c3 = 979711921/1073283121')

finish()
