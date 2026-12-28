#!/usr/bin/env python3
"""Exact finite controls for actual CFMP target nonconvexity and midpoint packet."""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import permutations
from random import Random
RNG=Random(291238)
n=9
p=[list(range(n)),[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
ip=[[q.index(i) for i in range(n)] for q in p]
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
ab=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),
    (1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[[a,3,4,b,8,9] for a,b in ab]
degree=[6,6,6,18,18,6,6,6,18,18]
assert Counter(sum(rows,[]))==dict(enumerate(degree))
# Independent actual face-owner union-find using physical vertex edges.
par=list(range(18*6))
def find(i):
    while i!=par[i]:
        par[i]=par[par[i]];i=par[i]
    return i
face_checks=0
for i in range(n):
    for f in range(4):
        j=n+p[f][i]
        for k,e in enumerate(E):
            if f not in e:
                par[find(6*i+k)]=find(6*j+k)
                assert rows[i][k]==rows[j][k]
                face_checks+=1
cl=defaultdict(set)
for i,row in enumerate(rows):
    for k,u in enumerate(row):cl[find(6*i+k)].add(u)
assert len(cl)==10 and all(len(v)==1 for v in cl.values())
assert len({next(iter(v)) for v in cl.values()})==10
def comps(excluded=None):
    unseen=set(range(2*n));out=[]
    while unseen:
        a=unseen.pop();todo=[a];comp={a}
        while todo:
            i=todo.pop()
            for f in range(4):
                if f==excluded:continue
                j=n+p[f][i] if i<n else ip[f][i-n]
                if j in unseen:
                    unseen.remove(j);todo.append(j);comp.add(j)
        out.append(comp)
    return out
assert len(comps())==1
links=[]
for f in range(4):
    comp,=comps(f)
    vs={rows[i][k] for i in comp for k,e in enumerate(E) if f in e}
    chi=len(vs)-len(comp)//2
    links.append((len(comp),len(vs),chi,1-chi//2))
assert links==[(18,5,-4,3)]*4
# Exact determinant direct from permutation formula independent of factor.
def detminus(x):
    M=[[F(int(i==j)) for j in range(4)] for i in range(4)]
    for (a,b),v in zip(E,x):M[a][b]=M[b][a]=-v
    res=0
    for pi in permutations(range(4)):
        term=(-1)**sum(pi[i]>pi[j] for i in range(4) for j in range(i+1,4))
        for i in range(4):term*=M[i][pi[i]]
        res+=term
    return -res
def factors(r,o):
    return (r+1)*(o+1)-9,49+(r-1)*(1-o)
def nd(x):
    r,a,b,o,c,d=x
    N=a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
    D1=r*r+a*a+d*d+2*r*a*d-1
    D2=r*r+b*b+c*c+2*r*b*c-1
    return N,D1*D2
def frame(j):
    a,b=E[j];c,d=sorted(set(range(4))-{a,b})
    perm=(a,b,c,d)
    return [E.index(tuple(sorted((perm[i],perm[j])))) for i,j in E]
base=list(map(F,[2,2,3,5,2,2,2,F(9,4),5,2]))
types=[(0,5),(0,6),(1,5),(1,6)];mass=[2,3,2,2]
assert [ab.count(t) for t in types]==mass
ordinary=[];bound=[];base_defects=Counter()
for i,row in enumerate(rows):
    x=[base[j] for j in row];delta=detminus(x)
    l,h=factors(x[0],x[3]);assert delta==l*h
    base_defects[delta]+=1
    if delta==0:
        bound.append(i)
        for j in range(6):
            ix=frame(j);N,D=nd([x[k] for k in ix])
            assert N*N==D and (N<0)==(j in (1,4))
    else:
        assert delta>0;ordinary.append(i)
assert len(bound)==len(ordinary)==9
assert set(u for i in ordinary for u in rows[i])==set(range(10))
assert set(base_defects)=={0,F(573,16),141,186}
# Boundary exact cosh gradients by central difference (quadratic in each coord).
xb=[F(2),F(5),F(2),F(2),F(5),F(2)]
grad=[]
for j in range(6):
    a=xb.copy();b=xb.copy();a[j]+=1;b[j]-=1
    grad.append((detminus(a)-detminus(b))/2)
assert grad==[144,-144,144,144,-144,144]
normal=[]
for a,b in types:
    v=[0]*10
    for j,t in zip([a,3,4,b,8,9],grad):v[j]+=t
    normal.append(v)
assert all(normal[0][j]+normal[3][j]==normal[1][j]+normal[2][j] for j in range(10))
# Three independent basis vectors witnessed by owners 3,1,6.
basis=[normal[0],[normal[2][j]-normal[0][j] for j in range(10)],
                 [normal[1][j]-normal[0][j] for j in range(10)]]
assert [[v[k] for v in basis] for k in (3,1,6)]==[[-144,0,0],[0,144,0],[0,0,144]]
# Rational endpoints from C,a,b triples rotated in the (1,4) plane.
def endpoint(C,a,b):
    tau=F(1,1000)
    s=[C*(1-tau*tau)/(1+tau*tau),F(a),F(b),2*C*tau/(1+tau*tau)]
    assert s[0]**2+s[3]**2==s[1]**2+s[2]**2
    S=sum(m*q for m,q in zip(mass,s));s=[q/S for q in s]
    assert sum(m*q for m,q in zip(mass,s))==1 and min(s)>0
    return s,(2*s[2]+2*s[3],3*s[1]+2*s[3])
sA,A=endpoint(37,12,35);sB,B=endpoint(53,28,45)
assert A==(F(3897115,10008224),F(9037009,45037008))
assert B==(F(45106045,140106034),F(21053021,70053017))
X,Y=(A[0]+B[0])/2,(A[1]+B[1])/2
f0=9*((1-X-Y)**2-X*X)-4*Y*Y
assert f0==F(6967933201248791592158143675,1244235998972092527689860929312)
assert f0>F(1,200) and 0<Y<X<1 and X+Y<F(9,10)
assert F(1,5)<Y<F(1,3) and F(1,4)<X<F(1,2)
assert F(304,100000)<F(1,200)
M0=567*6**8;m0=F(1,630000*6**36)
assert M0/m0==357210000*6**44
MT=72*(1+M0/m0);rho=F(1,100000)/MT
assert rho>0
# Exact actual rational cosh displacement for a chosen radicand tuple.
def displacement(q):
    assert q[0]+q[3]==q[1]+q[2]
    v=[F(0)]*10
    v[0]=q[0]/144;v[1]=q[2]/144;v[6]=(q[1]-q[0])/144
    assert max(map(abs,v))<F(1,1000)
    assert [sum(a*b for a,b in zip(u,v)) for u in normal]==q
    return v
qA=[s*s for s in sA];qB=[s*s for s in sB]
vA=displacement(qA);vB=displacement(qB)
# Strict excluded direction has exact generalized local inverse with q4<0.
b=[1-X-Y,Y,X,F(0)]
s=[b[i]/mass[i] for i in range(4)]
qM=[s[i]**2 for i in range(3)]
qM.append(qM[1]+qM[2]-qM[0])
assert min(qM[:3])>0 and qM[3]==-f0/36<0
vM=displacement(qM)
# Check signs throughout entire 0<epsilon<=1/100 using linear factor.
sign_checks=0
for v,q in [(vA,qA),(vB,qB),(vM,qM)]:
    for (a,o),q0 in zip(types,q):
        lin=3*(v[a]+v[o]);quad=v[a]*v[o]
        assert 48*lin==q0
        if q0>0:assert lin+min(F(0),quad)/10000>0
        else:assert lin+max(F(0),quad)/10000<0
        sign_checks+=1
# For ordinary rows baseline L>=3/4 and perturbation bound<1/1000.
assert F(3,4)>(F(4)+F(13,4))*F(1,10**7)+F(1,10**14)
# Exact rational samples on realized endpoint curves and generalized inverse
# model (NOT claiming the model target equals actual midpoint; scaled IFT
# in proof supplies exact matching and identical packet signs).
path_checks=0;model_flat_counts=[]
for name,v,expected in [('A',vA,0),('B',vB,0),('mid model',vM,2)]:
    for den in [100,101,137,200,500,1000,2000,10000]:
        eps=F(1,den);x=[a+eps**2*b for a,b in zip(base,v)]
        assert min(x)>1
        flat=[]
        for i,row in enumerate(rows):
            y=[x[k] for k in row];f,g=factors(y[0],y[3])
            delta=f*g;assert delta==detminus(y) and g>43
            if delta<0:flat.append(i)
            else:assert delta>0
            path_checks+=1
        assert len(flat)==expected
        if expected:
            assert flat==[i for i,t in enumerate(ab) if t==(1,6)]
    model_flat_counts.append(expected)
# Independently verify normalized coordinate membership formula for 2,000
# rational s-tuples satisfying compatibility; rotate arbitrary triples.
cone_checks=0
for _ in range(2000):
    a,b=RNG.randrange(1,30),RNG.randrange(1,30)
    C=a*a+b*b;u=abs(a*a-b*b);v=2*a*b
    if u==0:continue
    tau=F(RNG.randrange(1,30),100)
    s=[C*(1-tau*tau)/(1+tau*tau),F(u),F(v),2*C*tau/(1+tau*tau)]
    S=sum(m*q for m,q in zip(mass,s));s=[q/S for q in s]
    assert s[0]**2+s[3]**2==s[1]**2+s[2]**2
    b1,b2,b3,b4=[m*q for m,q in zip(mass,s)]
    X,Y,t=b3+b4,b2+b4,b4
    L=max(F(0),X+Y-1);U=min(X,Y)
    def f(t):return 9*((1-X-Y+t)**2+t*t-(X-t)**2)-4*(Y-t)**2
    assert L<=t<=U and f(t)==0 and f(L)<=0<=f(U)
    cone_checks+=1
print('PASS',face_checks,'actual face-owner identities;',18,'base determinant checks;',54,'boundary selected-role checks;',
      6,'boundary gradient entries;',sign_checks,'all-small-epsilon exact sign controls;',
      path_checks,'actual rational path determinant checks;',cone_checks,'compatible cone controls')
print('link genera',[v[3] for v in links],'midpoint f0',f0,'model strict-flat counts',model_flat_counts,
      'exact separation denominator',rho.denominator)

