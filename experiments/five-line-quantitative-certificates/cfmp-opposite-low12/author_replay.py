#!/usr/bin/env python3
"""Exact opposite-low high12 coupled turn proof and genuine 30-cell raw carrier."""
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

D=12;e=F(1,100);h=F(257,1000);h3=F(3,10);l2=F(533,1000);l3=F(82,100)
a=1+2*e+2*(1+e)*h3
rhs=[(1+h+l2)/7,(1+h+l2)/6,1/(1/(1+2*h)+2/a),a/2]
assert all(x>y for x,y in zip([h,h3,l2,l3],rhs))
# low ring first private, capped tail
m=F(2,25);w=F(21,100);S=2*m*m+4*w*w;q=F(51,100);l=F(9,20);M=w/(D-5)
CR=2*kap(3*M/l)/l;CA=2/(1-l);R1=2*S/(D-5);PR=R1*(h+l2)
Cang=max(2*Ku(q)+CA*q*q*h,(2+CA*(h+l2))*q*q/(D-4))
theta=F(73,100)
low=(Cang+2*kap(2*M)*R1+CR*PR+2*((1-theta)*Hup(2*m/(1-theta))+theta*Ku(q/theta))+4*Hup(2*w))/q
# high ring
m=F(1,D-2);l=F(11,20);CR=2*kap(3*m/l)/l;CA=2/(1-l)
R1=m*(1+F(1,D-5));PR=m*(2*h+(h+l2)/(D-5))
Cang=max(1+CA*h,(2+CA*(h+l2))/(D-4));B=2*kap(2*m)*(m+R1)+CR*PR
high2=4*(1+Cang)*B
assert low<F(157,50)<PL and high2<F(9)
assert (h+l2)/7<=2*h and min(x-y for x,y in zip([h,h3,l2,l3],rhs))==F(9,7000)
print('exact low mixed bound <157/50 <pi, high squared <9; strict finite slack9/7000')
from collections import defaultdict
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
P30=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],[11,9,7,8,3,10,0,13,4,14,12,6,5,2,1],[12,0,1,10,8,4,13,14,6,2,9,5,3,7,11],[6,5,12,7,13,9,14,8,1,4,2,3,0,11,10]]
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
    assert min(d[e] for e in low)>=6 and min(d[e] for e in high) >=12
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
        if e in low:
            assert all(z in high for z in ch)
            # actual attached neighbor apex is the omitted physical f;
            # its child edges to the old low endpoints are high.
            u,v=EP[j];assert f not in (u,v)
            t0=m[t][f]
            assert all(rows[t0][EP.index(tuple(sorted((f,x))))] in high for x in (u,v))
        else:assert sum(z in low for z in ch)<=1
        ring=rings[e];D=d[e]
        inside=[z for h,z in enumerate(ring) if h not in {(i+a)%D for a in range(-2,3)}]
        assert len(inside)==D-5 and (e in low or len(inside)>=7)
    for (t,j),(e,i) in sector.items():
        ring=rings[e];D=d[e];inside=[z for h,z in enumerate(ring) if h not in {(i+a)%D for a in range(-2,2)}]
        assert len(inside)==D-4 and len(inside)>=(2 if e in low else 8)
    links=[]
    for v,g in enumerate(genus):
        cc=bfs(0,lambda t:[m[t][f] for f in range(4) if f!=v]);assert len(cc)==n
        vv={rows[t][j] for t in cc for j,ab in enumerate(EP) if v in ab}
        assert len(vv)-3*n//2+n==2-2*g
        for e in vv:assert all(v in EP[j] for t,j in members[e])
        links.append((len(vv),3*n//2,n))
    # Every degree12 owner would have to be declared low under prior13;
    # every tetra already contains two unavoidable degree6 opposite lows.
    incompatible13=0
    for row in rows:
        jj=[j for j,e in enumerate(row) if d[e]<13]
        if len(jj)>2 or (len(jj)==2 and opposite[jj[0]]!=jj[1]):incompatible13+=1
    assert incompatible13>0 and all(d[e]==6 for e in low) and min(d[e] for e in high)==12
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
verify(P30,[6,16,18,6,14,12,6,14,6,18,6,6,12,6,6,16,6,6],[0,3,6,8,10,11,13,14,16,17],[4,4,4,4],[0,0,30],True)
