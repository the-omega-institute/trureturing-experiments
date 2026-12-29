#!/usr/bin/env python3
"""Exact conic capped witness, heterogeneous threshold17 and real carriers."""
from fractions import Fraction as F
def kap(x):return 1+x*x/(6*(1-x*x))
def Hup(x,N=40):return sum(x**(2*j)/F(2*j*(2*j-1)) for j in range(1,N+1))+x**(2*N+2)/(F((2*N+2)*(2*N+1))*(1-x*x))
def atan_bounds(x,n=40):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n));return s,s+x**(2*n+1)/F(2*n+1)
PL=4*sum(atan_bounds(x)[0] for x in (F(1,2),F(1,3)));PU=4*sum(atan_bounds(x)[1] for x in (F(1,2),F(1,3)))
def Au(x):
 if x<=F(1,2):return atan_bounds(x)[1]
 if x>=2:return PU/2-atan_bounds(1/x)[0]
 y=(x-1)/(x+1);return PU/4+(atan_bounds(y)[1] if y>=0 else -atan_bounds(-y)[0])
def Ll(x):
 r=(x-1)/(x+1);return 2*sum(r**(2*j+1)/F(2*j+1) for j in range(60))
def Ku(x):return x*Au(x)-Ll(1+x*x)/2
D=17
h,h3,la,lm,l3=[F(x,1000) for x in (201,219,1024,1192,2842)]
eps=F(1,10);a=1+2*eps+2*(1+eps)*l3;b=3+4*h3
rhs=[(1+h+lm)/(D-5),(1+h+lm)/(D-6),1/(1/(1+2*h)+2/a),1/(1/(1+2*la)+2/b),(a+b)/4]
assert all(x>y for x,y in zip((h,h3,la,lm,l3),rhs))
# low: first all private, coupled tail
m=F(1,5);w=F(2,5);S=m*m+2*w*w;q=F(11,10);l=F(9,20);M=w/(D-5)
CR=2*kap(3*M/l)/l;CA=2/(1-l)
R1=2*S/(D-5);PR=R1*(h+lm);A1=F(1,D-4);PA=A1*(h+lm)
th=F(11,20)
low=(2*kap(2*M)*R1+CR*PR+q*q*(2*A1+CA*PA)+(1-th)*Hup(2*m/(1-th))+th*Ku(q/th)+Ku(q)+2*Hup(2*w))/q
print('triangle ring exact mixed bound <31/10')
# high: triangle spoke apex halves, star private. Angular first interior one of each phase.
l=F(1,2);m=F(1,D-2);CR=2*kap(3*m/l)/l;CA=2/(1-l)
R1= m*(1+F(1,D-5));PR=m*(F(3,2)*h3+(h+lm)/(D-5))
Cang=1/(1/(2+2*CA*h)+1/(2+2*CA*la))
B=2*kap(2*m)*(m+R1)+CR*PR
high2=4*(1+Cang)*B
print('star ring exact squared bound <9')
assert low<F(31,10)<PL and high2<F(9)

# Exact capped conductance formula and matrix Schur witness.
from itertools import combinations,permutations
from random import Random
def capc(g):
    G=sum(g)
    if not G:return F(0)
    z=max(F(0),2*g[-1]-G,2*g[-2]-G)
    return G-z*z/G
def policy_g(g):
    G=sum(g)
    if not G:return None
    p=[x/G for x in g]
    high=[i for i in (len(g)-2,len(g)-1) if p[i]>F(1,2)]
    if high:
        i=high[0];S=G-g[i]
        if S==0:return None
        p=[F(1,2) if j==i else F(1,2)*x/S for j,x in enumerate(g)]
    return p
rng=Random(2917)
for _ in range(10000):
    g=[F(rng.randrange(0,20),rng.randrange(1,19)) for _ in range(rng.randrange(2,7))]
    p=policy_g(g);f=capc(g)
    if p is None:assert f==0;continue
    assert sum(p)==1 and max(p[-2:])<=F(1,2) and all(not x or y for x,y in zip(p,g))
    cost=sum(x*x/y for x,y in zip(p,g) if y)
    assert f*cost==1 and f>=0
    G=sum(g);z=max(F(0),2*g[-1]-G,2*g[-2]-G);v=z*z/G
    assert v*G==z*z and G-v==f
# Four exact face-color Schur complement PSD representatives; full child
# type assignment verified from actual physical old tetrahedron.
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
def det(A):
    n=len(A);v=F(0)
    for p in permutations(range(n)):
        term=F((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
        for i,j in enumerate(p):term*=A[i][j]
        v+=term
    return v
minorcount=0
for apex in range(4):
    old=[i for i in range(4) if i!=apex];ed=list(combinations(old,2))
    A=[[1,1,1]]+[[int(v in e) for e in ed] for v in old]
    U=[F(1)]+[h3 if 0 in (apex,v) else l3 for v in old]
    eta=[eps if 0 in e else F(1) for e in ed]
    C=[[sum(U[k]*A[k][i]*A[k][j] for k in range(4)) for j in range(3)] for i in range(3)]
    ds=[1/(sum(C[i][j]*eta[j] for j in range(3))/eta[i]) for i in range(3)]
    M=[[(1/U[i] if i==j else F(0))-sum(A[i][k]*ds[k]*A[j][k] for k in range(3)) for j in range(4)] for i in range(4)]
    for n in range(1,5):
        for I in combinations(range(4),n):
            assert det([[M[i][j] for j in I] for i in I])>=0;minorcount+=1
# Minimum-option subsets of the universal state policy, exact reciprocal
# surplus independent of extra private options or enabled star apex choices.
Gs=[[1/(1+h+lm)]*12+[F(0),F(0)],[1/(1+h+lm)]*11+[F(0),F(0)],
    [1/(1+2*h),1/a,1/a],[1/(1+2*la),1/b,1/b],[1/a,1/b]]
assert all(capc(g)>1/u for u,g in zip((h,h3,la,lm,l3),Gs))
print('10000 exact capped conductance cases,',minorcount,'exact face LMI principal minors and five strict reciprocal surpluses')
from collections import defaultdict
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
P18=[[7,6,0,1,2,8,3,5,4],[0,1,2,3,4,5,6,7,8],[1,2,3,4,5,6,7,8,0],[2,3,4,5,6,7,8,0,1]]
P36=[[7,12,17,5,8,14,10,16,0,1,9,3,6,2,13,11,4,15],[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,0],[5,6,7,8,9,10,11,12,13,14,15,16,17,0,1,2,3,4]]
def bfs(r,adj):
    q=[r];seen={r}
    for t in q:
        for u in adj(t):
            if u not in seen:seen.add(u);q.append(u)
    return seen
def verify(P,degrees,genus,oldcounts):
    k=len(P[0]);n=2*k;S=12*k
    assert all(sorted(p)==list(range(k)) for p in P)
    m=[[k+P[f][t] if t<k else P[f].index(t-k) for f in range(4)] for t in range(n)]
    assert len(bfs(0,lambda t:m[t]))==n
    for t in range(n):
        for f in range(4):
            assert m[m[t][f]][f]==t and (t<k)!=(m[t][f]<k)
            face_map={v:v for v in range(4) if v!=f}
            assert (0 in face_map)==(f!=0)
    def sid(t,f,j):return ((t if t<k else m[t][f])*4+f)*3+FE[f].index(j)
    def sface(s):return s//12,(s//3)%4,FE[(s//3)%4][s%3]
    def others(s):return [3*(s//3)+r for r in range(3) if r!=s%3]
    rings=[];members=[];ringof={};sector={};rows=[[-1]*6 for _ in range(n)]
    for t in range(n):
        for j in range(6):
            if (t,j) in sector:continue
            f,g=[i for i in range(4) if j in FE[i]]
            f0=f;g0=g;cur=t;ring=[];cells=[];e=len(rings)
            endpoints=EP[j]
            while True:
                assert (cur,j) not in sector
                s=sid(cur,f,j);assert s not in ringof
                sector[cur,j]=(e,len(ring));rows[cur][j]=e
                ringof[s]=(e,len(ring));ring.append(s);cells.append((cur,j))
                face_map={v:v for v in range(4) if v!=f}
                endpoints=tuple(face_map[v] for v in endpoints)
                cur=m[cur][f];f,g=g,f
                if cur==t:break
            assert (f,g)==(f0,g0) and endpoints==EP[j]
            rings.append(ring);members.append(cells)
    assert len(sector)==6*n and len(ringof)==S
    d=list(map(len,rings));assert d==degrees and sum(d)==6*n
    star={rows[t][j] for t in range(n) for j in range(3)}
    tri={rows[t][j] for t in range(n) for j in range(3,6)}
    assert star.isdisjoint(tri) and star|tri==set(range(len(d)))
    assert min(d[e] for e in star) >=17 and min(d[e] for e in tri)>=6
    # Actual same physical face states and their other two slots.
    for s in range(S):
        t,f,j=sface(s);e,i=ringof[s]
        assert rows[t][j]==rows[m[t][f]][j]==e
        child=[ringof[z][0] for z in others(s)]
        if e in star:assert f!=0 and sum(z in star for z in child)==1
        elif f==0:assert all(z in tri for z in child)
        else:assert all(z in star for z in child)
        r=rings[e];D=d[e]
        inside=[z for h,z in enumerate(r) if h not in {(i+a)%D for a in range(-2,3)}]
        assert len(inside)==D-5
        if e in tri:
            assert D%2==0
            assert any((sface(z)[1]==0)!=(f==0) for z in inside)
            assert all((sface(r[h])[1]==0)!=(sface(r[(h+1)%D])[1]==0) for h in range(D))
        else:assert len(inside)>=12
    # For each actual local angular current-one, opposite face types and private choices.
    for (t,j),(e,i) in sector.items():
        r=rings[e];D=d[e]
        inside=[z for h,z in enumerate(r) if h not in {(i+a)%D for a in range(-2,2)}]
        assert len(inside)==D-4
        if e in tri:
            assert (sface(r[(i-1)%D])[1]==0)!=(sface(r[i])[1]==0)
            assert any(sface(z)[1]!=0 for z in inside)
            assert rows[t][(j+3)%6] in star
        else:
            assert len(inside)>=13 and rows[t][(j+3)%6] in tri
    # Literal first-layer B-side shared apices in each marked star ring:
    # each actual sector has old boundary face omitting the marked apex0.
    # Its fresh attached apex is physical0, all three children star.
    shared_checks=0
    for e in star:
        D=d[e];r=rings[e]
        for k0,(t,j) in enumerate(members[e]):
            assert j in (0,1,2) and 0 in EP[j]
            assert all(rows[m[t][0]][u] in star for u in (0,1,2))
            # Actual B-face over sector k is distinct in the genuine layer.
            # Assign ring old throughputs, each B-spoke equally split to its
            # two incident B faces; no other B-apex radial contributor.
            mm=F(1,D-2);ms=[F(0) if i in (k0,(k0+1)%D) else mm for i in range(D)]
            hs=[x/2 for x in ms]
            rv=[hs[i]+hs[(i+1)%D] for i in range(D)]
            pc=h3*sum(rv[i]**2+hs[i]**2+hs[(i+1)%D]**2 for i in range(D))
            assert sum(rv[i]**2 for i in range(D))<=mm
            assert pc<=F(3,2)*h3*mm and max(rv)<=mm
            shared_checks+=1
    assert shared_checks==sum(d[e] for e in star)
    links=[]
    for v,g in enumerate(genus):
        cc=bfs(0,lambda t:[m[t][f] for f in range(4) if f!=v]);assert len(cc)==n
        vv={rows[t][j] for t in cc for j,ab in enumerate(EP) if v in ab}
        assert len(vv)-3*n//2+n==2-2*g
        for e in vv:assert all(v in EP[j] for t,j in members[e])
        links.append((len(vv),3*n//2,n))
    # Both previous greatest-set tests fail for ALL candidate sets.
    def good(e,H):return sum(all(ringof[z][0] in H for z in others(s)) for s in rings[e])
    out=[]
    for lo,hi,target in zip([5,6],[11,9],oldcounts):
        H=set(range(len(d)))
        while True:
            rm={e for e in H if good(e,H)<hi}
            if not rm:break
            H-=rm
        count=[good(e,H) for e in range(len(d))];assert count==target and min(count)<lo
        out.append(count)
    print('actual',n,'cells, degrees',d,'star',sorted(star),'links',links,'all',6*n,'local sector phase checks; both prior count tests fail',out)
verify(P18,[18,18,18,12,10,10,6,8,8],[4,3,3,3],[[0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0]])
verify(P36,[18,36,36,10,6,22,18,10,30,16,14],[8,7,7,7],[[16,26,23,9,3,15,17,8,23,16,11],[16,31,28,9,4,18,17,8,27,16,12]])
