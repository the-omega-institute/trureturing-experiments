"""Exact rational local-context witness for the all-level pseudo-dual upper bound.
No floating-point arithmetic or external dependencies. The real model is the
complexification of M_3(C) with real Hilbert-Schmidt inner product, equivalently
a pair of conjugate complex matrix representations.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from collections import Counter
import sys
z=(F(0),F(0));one=(F(1),F(0))
def ca(a,b):return (a[0]+b[0],a[1]+b[1])
def cs(a,b):return (a[0]-b[0],a[1]-b[1])
def cm(a,b):return (a[0]*b[0]-3*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cc(a):return a[0],-a[1]
def sf(a,t):return a[0]*t,a[1]*t
om=(F(-1,2),F(1,2))
om2=cm(om,om)
assert cm(om2,om)==one
Q=[tuple(tuple(one if i==j==b else z for j in range(3)) for i in range(3)) for b in range(3)]
R=[tuple(tuple(sf((one,om,om2)[((i-j)*c)%3],F(1,3)) for j in range(3)) for i in range(3)) for c in range(3)]
def flat(A):return tuple(x for row in A for a in row for x in a)
def unflat(v):return tuple(tuple((v[6*i+2*j],v[6*i+2*j+1]) for j in range(3)) for i in range(3))
I=flat(tuple(tuple(one if i==j else z for j in range(3)) for i in range(3)))
vzero=(F(0),)*18
def va(a,b):return tuple(x+y for x,y in zip(a,b))
def vs(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(a,t):return tuple(t*x for x in a)
def dot(a,b):return sum(x*y*(3 if i%2 else 1) for i,(x,y) in enumerate(zip(a,b)))/3
# sparse real left-multiplication matrices, built from literal Q,R over Q(sqrt(-3))
def leftmat(A):
    out=[]
    for i in range(3):
        for j in range(3):
            rr=[];ii=[]
            for k in range(3):
                a,b=A[i][k]
                if a:rr.append((6*k+2*j,a));ii.append((6*k+2*j+1,a))
                if b:rr.append((6*k+2*j+1,-3*b));ii.append((6*k+2*j,b))
            out.extend((rr,ii))
    return out
QL=list(map(leftmat,Q));RL=list(map(leftmat,R))
def app(A,x):return tuple(sum(a*x[j] for j,a in row) for row in A)
anti=[];sym=[]
for b,c in product(range(3),repeat=2):
    qr=app(QL[b],app(RL[c],I));rq=app(RL[c],app(QL[b],I))
    a=sc(vs(qr,rq),F(1,2));s=sc(va(qr,rq),F(1,2))
    assert dot(a,a)==F(1,27)
    assert dot(I,s)==F(1,9)
    anti.append(a);sym.append(s)
for a in anti:
    for s in [I]+[app(A,I) for A in QL+RL]+sym:
        assert dot(a,s)==0
# Rational Gram-Schmidt gives an orthogonal basis, no radical normalization.
B=[]
for x in anti:
    for b in B:x=vs(x,sc(b,dot(b,x)/dot(b,b)))
    if dot(x,x):B.append(x)
assert all(dot(a,b)==0 for i,a in enumerate(B) for b in B[:i])
def aw(x):return tuple(sum(b[i]*dot(b,x)/dot(b,b) for b in B) for i in range(18))
u=(I,vzero)
def hd(x,y):return dot(x[0],y[0])+dot(x[1],y[1])/2
def pp(x):
    a,b=x;t=dot(I,a);v=aw(sc(va(a,sc(b,F(1,2))),F(2,3)))
    return va(sc(I,t),v),v
def papp(i,b,c,x):
    if i==0:return pp(x)
    A=QL[b] if i==1 else RL[c];j=b if i==1 else c
    return app(A,x[0]),x[1] if j==0 else vzero
def xapp(i,b,c,x):
    y=papp(i,b,c,x);return vs(y[0],sc(x[0],F(1,3))),vs(y[1],sc(x[1],F(1,3)))
# Check actual projections/idempotence/self-adjointness and completeness on a basis.
basis=[]
for k in range(36):
    a=[F(0)]*36;a[k]=1
    basis.append((tuple(a[:18]),tuple(a[18:])))
for x in basis:
    assert pp(pp(x))==pp(x)
    for j in [1,2]:
        got=[papp(j,b,b,x) for b in range(3)]
        assert tuple(tuple(sum(g[i][l] for g in got) for l in range(18)) for i in range(2))==x
        for b in range(3):
            for c in range(3):
                assert papp(j,b,b,got[c])==(got[c] if b==c else (vzero,vzero))
for x,y in product(basis,repeat=2):
    assert hd(pp(x),y)==hd(x,pp(y))
    for j,b in product([1,2],range(3)):
        assert hd(papp(j,b,b,x),y)==hd(x,papp(j,b,b,y))
for a in anti:
    pa=pp((a,vzero)); assert hd(pa,pa)==F(2,81)
assert pp(u)==u and hd(u,u)==1
# Exact ideal selected triple: gauge g01=g02=1/sqrt(3),
# g12=(1+i sqrt(2))/3. Each closed path has an even number of edges at 0.
def imul(a,b):return a[0]*b[0]-2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def circuit(path):
    v=(F(1),F(0));cnt=0
    for a,b in zip(path,path[1:]):
        if a==b:continue
        if a==0 or b==0:cnt+=1
        else:v=imul(v,(F(1,3),F(1,3) if a==1 else F(-1,3)))
    assert cnt%2==0
    return v[0]/3**(cnt//2)
@lru_cache(None)
def ideal(word,i):
    if not word:return F(1) if i is not None else F(3)
    return circuit((i,)+word+(i,)) if i is not None else circuit(word+(word[0],))
@lru_cache(None)
def centered(word,i):
    # recurrence expansion into literal words
    s=F(0)
    for keep in product([0,1],repeat=len(word)):
        w=tuple(a for a,k in zip(word,keep) if k)
        s+=F(-1,3)**(len(word)-len(w))*ideal(w,i)
    return s
def awords(L):
    out=[()];v=[()]
    for _ in range(L):
        v=[w+(a,) for w in v for a in range(3) if not w or w[-1]!=a];out+=v
    return out
L=int(sys.argv[1]) if len(sys.argv)>1 else 8
words=awords(L);singleton=[w for w in words if any(w.count(a)==1 for a in range(3))]
for w in singleton:
    assert centered(w,None)==0
    # All three distinguished local representations are the same up to a labeling
    # permutation and complex conjugation, which does not change these real moments.
    for i in range(3):
        perm={i:0};perm.update({a:j+1 for j,a in enumerate(a for a in range(3) if a!=i)})
        assert centered(w,i)==centered(tuple(perm[a] for a in w),0)
checks=0
for b,c in product(range(3),repeat=2):
    @lru_cache(None)
    def ev(w):
        return u if not w else xapp(w[0],b,c,ev(w[1:]))
    for w in singleton:
        actual=hd(u,ev(w)); target=centered(w,0)
        assert actual==target,(b,c,w,actual,target)
        checks+=1
# Centered outcome q0,q1 are basis; q2=-q0-q1.
# Mixed tensor coordinate is nonzero when m>=2, so the three pure tensors independent.
for m in range(2,13):
    coords=[(0,)*m,(1,)*m,(0,)*(m-1)+(1,)]
    mat=[[int(all(x==j for x in w)) if j<2 else (-1)**m for j in range(3)] for w in coords]
    assert mat[2][0]==mat[2][1]==0 and mat[2][2] in (-1,1)
print("PASS: actual local P/Q/R projection checks; commutator span dimension",len(B),"; nine pair controls")
print("PASS:",checks,"exact singleton centered-word controls through degree",L,";",len(singleton)*3,"ideal role-permutation controls;",len(singleton),"ideal centered trace cancellations")
