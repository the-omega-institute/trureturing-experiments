#!/usr/bin/env python3
"""Exact heterogeneous star/triangle turn bounds and literal raw carriers."""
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
h=F(4,13);LA=1+2*h;LM=1+2*LA
A= (1+h+LM)/19
R=2*h*(F(1,25)+F(8,25))
q=F(21,20);theta=F(11,20)
low=(2*q*q*A+2*kap(F(2,45))*R+(1-theta)*Hup(F(2,5)/(1-theta))+theta*Ku(q/theta)+Ku(q)+2*Hup(F(4,5)))/q
high2=4*(1+2*LA)*2*kap(F(2,21))*(1+h+LM)/21
assert low<F(31,10)<PL and high2<F(9)<PL**2
print('star squared bound <9, triangle bound <31/10 < pi')
# finite coupled class D>=8
h2,h3,a,m,l=F(21,5),F(32,5),F(32,5),F(36,5),F(17)
eps=F(1,10);aa=1+2*eps+2*(1+eps)*l;bb=3+4*h3
rhs=[(1+h2+m)/3,(1+h2+m)/2,1/(1/(1+2*h2)+2/aa),1/(1/(1+2*a)+2/bb),(aa+bb)/4]
assert all(x>y for x,y in zip([h2,h3,a,m,l],rhs));print('finite exact slack',min(x-y for x,y in zip([h2,h3,a,m,l],rhs)))

from collections import defaultdict
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
P26=[[9,8,1,7,3,2,11,12,0,6,4,5,10],[0,1,2,3,4,5,6,7,8,9,10,11,12],[1,2,3,4,5,6,7,8,9,10,11,12,0],[2,3,4,5,6,7,8,9,10,11,12,0,1]]
P52=[[4,25,23,16,21,14,8,11,2,15,17,0,24,9,18,20,7,12,13,1,22,3,5,6,10,19],[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,0],[3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,0,1,2]]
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
    assert min(d[e] for e in star)>=23 and min(d[e] for e in tri)>=6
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
        else:assert len(inside)>=18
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
            assert len(inside)>=19 and rows[t][(j+3)%6] in tri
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
verify(P26,[26,26,26,16,20,18,8,10,6],[6,5,5,5],[[19,17,18,13,15,14,6,7,3],[19,17,18,13,15,14,6,7,3]])
verify(P52,[26,52,52,14,8,40,26,6,26,8,10,12,16,8,8],[12,10,10,9],[[17,28,21,7,5,23,16,5,16,5,7,8,11,4,7],[22,41,33,10,7,27,22,5,19,7,9,9,15,6,7]])
