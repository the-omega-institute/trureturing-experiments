#!/usr/bin/env python3
"""Exact opposite-low high13 strict turn constants and raw carriers."""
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

h=F(2,5);L=F(9,5);A=F(9,10);q=F(13,25)
m=F(2,25);w=F(21,100);R=2*h*(2*m*m+4*w*w)
theta=F(73,100)
low=(2*q*q*A+2*kap(F(21,400))*R+2*((1-theta)*Hup(2*m/(1-theta))+theta*Ku(q/theta))+4*Hup(2*w))/q
high2=4*(1+2*A)*2*kap(F(2,11))*(1+h+L)/11
assert low<F(31,10)<PL and high2<F(9)
assert (1+h+L)/8==h and 1+2*h==L and (1+2*h)/2==A
print('exact uniform no-adjacent-low high squared <9, low mixed bound <31/10')
from collections import defaultdict
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
P20=[[0,1,2,3,4,5,6,7,8,9],[5,2,4,6,1,7,8,3,9,0],[3,7,1,5,0,9,4,8,6,2],[2,6,5,9,7,4,3,1,0,8]]
P32=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15],[10,11,8,14,9,0,4,3,15,12,5,13,6,1,7,2],[3,4,15,5,8,2,7,1,0,10,6,14,9,11,12,13],[8,9,0,7,6,1,14,12,11,2,3,5,13,15,10,4]]
def bfs(r,adj):
    q=[r];seen={r}
    for t in q:
        for u in adj(t):
            if u not in seen:seen.add(u);q.append(u)
    return seen
def verify(P,degrees,low,genus,expected,check_good):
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
    low=set(low);high=set(range(len(d)))-low
    assert min(d[e] for e in low)>=6 and min(d[e] for e in high)>=13
    opposite=[3,4,5,0,1,2]
    counts=[0,0,0]
    for row in rows:
        jj=[j for j,e in enumerate(row) if e in low]
        assert len(jj)<=2 and all(opposite[a]==b for a,b in zip(jj,jj[1:]))
        counts[len(jj)]+=1
    assert counts==expected
    for s in range(S):
        t,f,j=sface(s);e,i=ringof[s]
        assert rows[t][j]==rows[m[t][f]][j]==e
        ch=[ringof[z][0] for z in others(s)]
        if e in low:assert all(z in high for z in ch)
        else:assert sum(z in low for z in ch)<=1
        ring=rings[e];D=d[e]
        inside=[z for h,z in enumerate(ring) if h not in {(i+a)%D for a in range(-2,3)}]
        assert len(inside)==D-5 and (e in low or len(inside)>=8)
    for (t,j),(e,i) in sector.items():
        ring=rings[e];D=d[e];inside=[z for h,z in enumerate(ring) if h not in {(i+a)%D for a in range(-2,2)}]
        assert len(inside)==D-4 and len(inside)>=(2 if e in low else 9)
    links=[]
    for v,g in enumerate(genus):
        cc=bfs(0,lambda t:[m[t][f] for f in range(4) if f!=v]);assert len(cc)==n
        vv={rows[t][j] for t in cc for j,ab in enumerate(EP) if v in ab}
        assert len(vv)-3*n//2+n==2-2*g
        for e in vv:assert all(v in EP[j] for t,j in members[e])
        links.append((len(vv),3*n//2,n))
    oldJ=[0]*len(d)
    for row in rows:
        for j,e in enumerate(row):
            oldJ[e]=max(oldJ[e],sum(d[row[a]]==6 for a in range(6) if a not in (j,opposite[j])))
    oldfail=[(e,d[e],oldJ[e]) for e in range(len(d)) if d[e]>6 and d[e]<[10,11,21][oldJ[e]]]
    assert oldfail
    if check_good:
        def good(e,H):return sum(all(ringof[z][0] in H for z in others(s)) for s in rings[e])
        for lo,hi in [(5,11),(6,9)]:
            H=set(range(len(d)))
            while True:
                rm={e for e in H if good(e,H)<hi}
                if not rm:break
                H-=rm
            assert not H and min(good(e,H) for e in range(len(d)))<lo
    print('actual',n,'cells, degrees',d,'counts',counts,'links',links,'local phase checks',6*n,'old cap threshold fails',oldfail,'old goodspoke empty',check_good)
verify(P20,[14,20,20,14,20,20,6,6],[6,7],[4,4,4,4],[10,8,2],False)
verify(P32,[6,32,14,6,32,14,6,6,6,18,6,6,6,18,8,8],[0,3,6,7,8,10,11,12,14,15],[5,5,5,5],[0,0,32],True)
