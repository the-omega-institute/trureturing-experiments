#!/usr/bin/env python3
"""Exact finite controls for the two-fixed-basis degree-six pseudoexpectation.
No SDP solver or random floating point; this is a structural replay, not a
replacement for the arbitrary-d charge-sector and degree-eight analytic proofs."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from collections import defaultdict
from random import Random
import sympy as sp

# Cyclotomic F/projector arithmetic using exact coefficient polynomials.
x=sp.Symbol('x')
class Ring:
    def __init__(self,d):
        self.d=d; self.mod=sp.Poly(sp.cyclotomic_poly(d,x),x,domain=sp.QQ)
        self.r=self.mod.degree(); self.zero=(Q(0),)*self.r
        self.one=(Q(1),)+(Q(0),)*(self.r-1)
        self.basis=[self.reduce([Q(int(i==j)) for i in range(d)]) for j in range(d)]
    def reduce(self,a):
        a=list(a)
        while len(a)>self.r:
            c=a.pop()
            if not c: continue
            shift=len(a)-self.r
            for k in range(self.r): a[shift+k]-=c*Q(self.mod.nth(k))
        return tuple(a+[Q(0)]*(self.r-len(a)))
    def add(self,a,b):return tuple(u+v for u,v in zip(a,b))
    def scale(self,a,c):return tuple(c*u for u in a)
    def mul(self,a,b):
        out=[Q(0)]*(2*self.r-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):out[i+j]+=u*v
        return self.reduce(out)
    def z(self,k):return self.basis[k%self.d]

def cond_moment(r,typ,fs):
    # fs: list (labelled-column, row, column), all from SAME basis.
    labs=sorted(set(i for i,_,_ in fs)); total=r.zero; count=0
    for p in permutations(range(r.d),len(labs)):
        mapping=dict(zip(labs,p)); v=r.one
        for label,a,b in fs:
            j=mapping[label]
            w=(r.one if a==b==j else r.zero) if typ==0 else r.scale(r.z((a-b)*j),Q(1,r.d))
            v=r.mul(v,w)
        total=r.add(total,v); count+=1
    return r.scale(total,Q(1,count))

def moment(r, fs, typ_assignments):
    # fs list (basis, label, row, col); exact independent permutations
    # CONDITIONAL on prescribed type tuple (which may be correlated).
    by=defaultdict(list)
    for k,i,a,b in fs:by[k].append((i,a,b))
    total=r.zero
    for ts in typ_assignments:
        v=r.one
        for k,gs in by.items():v=r.mul(v,cond_moment(r,ts[k],gs))
        total=r.add(total,v)
    return r.scale(total,Q(1,len(typ_assignments)))

def star(m,a):return [tuple(t if k==a else 1-t for k in range(m)) for t in (0,1)]
def iid(m):return list(product((0,1),repeat=m))
def canonical(m,fs):
    b=sorted(set(k for k,*_ in fs))
    if len(b)==2:
        out=[]
        for t in (0,1):
            z=[0]*m;z[b[0]]=t;z[b[1]]=1-t;out.append(tuple(z))
        return out
    return iid(m)

rng=Random(6208); panels=0
for d in range(2,8):
    r=Ring(d); m=4
    for t,j,a,b in product((0,1),range(d),range(d),range(d)):
        assert cond_moment(r,t,[(j,a,b)])==r.scale(r.one,Q(int(a==b),d))
    for k in (1,2,3):
        for _ in range(100):
            fs=[(rng.randrange(m),rng.randrange(d),rng.randrange(d),rng.randrange(d)) for j in range(k)]
            L=moment(r,fs,canonical(m,fs))
            for a in range(m):
                if k<=2 or any(z[0]==a for z in fs):
                    assert L==moment(r,fs,star(m,a));panels+=1
            if k<=2:
                assert L==moment(r,fs,iid(m));panels+=1

# Charge sector support combinatorics, ignore component coordinate since charge
# indexed only by labelled column. Signed literal is v or conjugate v.
sectors=0; pairs=0; balanced=0
for m,d in [(2,2),(3,2),(3,3),(4,3)]:
    N=m*d; charge_groups=defaultdict(list)
    for k in range(4):
        for mon in combinations_with_replacement(range(2*N),k):
            ch=[0]*N
            for lit in mon:ch[lit%N]+=1 if lit<N else -1
            charge_groups[tuple(ch)].append(mon)
    for ch, ms in charge_groups.items():
        nonzero=[i for i,j in enumerate(ch) if j]
        a=nonzero[0]//d if nonzero else None; sectors+=1
        for u,v in product(ms,repeat=2):
            uv=tuple((lit+N)%(2*N) for lit in u)+v
            ch2=[0]*N
            for lit in uv:ch2[lit%N]+=1 if lit<N else -1
            assert not any(ch2)
            bs=[(lit%N)//d for lit in uv]
            assert len(set(bs))<=3 and len(uv)<=6
            if a is None:assert len(uv)<=4
            else:assert a in bs
            pairs+=1

# Seventh-root phase averaging nonzero charge vanishes in the permitted degree.
r=Ring(7)
for q in range(-6,7):
    z=r.zero
    for t in range(7):z=r.add(z,r.z(q*t))
    assert z==r.scale(r.one,Q(7*int(q==0)))

# Exact symbolic nullspace and row/column trace identities
c,a,b=sp.symbols('c a b',real=True); rr=a+sp.I*b
M=sp.Matrix([[c,rr],[sp.conjugate(rr),c]])
g=sp.Matrix([c,-sp.conjugate(rr)])
p=c*c-a*a-b*b
assert all(sp.expand(z)==0 for z in M*g-sp.Matrix([p,0]))
assert sp.expand((g.conjugate().T*M*g)[0]-c*p)==0
n=3
A=sp.Matrix(n,n,lambda i,j:sp.Symbol(f'a{i}{j}',real=True)+sp.I*sp.Symbol(f'b{i}{j}',real=True))
I=sp.eye(n)
assert sp.expand(sp.trace((A*A.conjugate().T-I)**2)-sp.trace((A.conjugate().T*A-I)**2))==0
for d in range(2,20):
    for m in (d,d+1,d+2,2*d+5):
        gram=sp.eye(d)-sp.ones(d)/d
        assert sp.trace(gram*gram)==d-1
        D=d*d-1; q=m*(d-1); assert (D*q-q*q<0)==(m>d+1)
print(f'PASS exact finite-star cyclotomic comparisons={panels}; charge sectors={sectors}, ordered Gram pairs={pairs}; 13 phase characters; exact localizer/null trace and counting controls')
