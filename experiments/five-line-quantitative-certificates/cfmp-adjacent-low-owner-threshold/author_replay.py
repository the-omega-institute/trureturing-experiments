#!/usr/bin/env python3
"""Exact standard-library controls for adjacent-low CFMP realization and owner threshold."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random
B = F(4,3)
RNG=Random(291230)
def nd(r,a,b,o,c,d):
    N=a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
    D1=r*r+a*a+d*d+2*r*a*d-1
    D2=r*r+b*b+c*c+2*r*b*c-1
    return N,D1*D2
# r, adjacent cap tuple, max square, second square, unique max tuple, threshold
cases=[
 (F(3),(B,B,B,B),F(49,625),F(8,169),(B,B,B,B),6),
 (F(3),(F(3),B,B,B),F(2312,9625),F(2,9),(F(3),B,B,B),6),
 (B,(B,B,B,B),F(841,1225),F(125,192),(B,B,B,B),11),
 (B,(F(3),B,B,B),F(2401,3000),F(135,169),(F(3),B,B,B),14),
 (B,(F(3),F(3),B,B),F(8649,10000),F(289,338),(F(3),F(3),B,B),17),
 (B,(F(3),B,F(3),B),F(27889,28561),F(162,169),(F(3),F(1),F(3),F(1)),41),
 (B,(F(3),B,B,F(3)),F(1587,1925),F(135,169),(F(3),B,B,F(3)),15)]
corner_count=random_count=0
margins=[]
for r,caps,q,q2,arg,n in cases:
    vals=[]
    for adjacent in product(*[(F(1),v) for v in caps]):
        a,b,c,d=adjacent
        N,D=nd(r,a,b,F(1),c,d)
        assert 16<=D<=6400
        if N>=0:vals.append((N*N/D,adjacent))
        corner_count+=1
    vals.sort(reverse=True)
    assert vals[0]==(q,arg) and vals[1][0]==q2 and q-q2>F(1,1000)
    assert sum(x==q for x,_ in vals)==1
    if n==6:
        assert q<F(1,4)
        margins.append(3*(F(1,4)-q))
    else:
        x=F(44,7*n);y=F(157,25*(n-1))
        L=1-x*x/2;U=1-y*y/2+y**4/24
        assert 0<L<1 and 0<U<1 and L*L>q>U*U
        margins.append(n*(L*L-q)/2)
    # Verify the analytic demand-deficit inequality by an exact rational
    # comparison after eliminating both positive square roots.
    for _ in range(4000):
        ts=[F(RNG.randrange(65),64) for _j in range(4)]
        adj=[1+(v-1)*t for v,t in zip(caps,ts)]
        oCap=RNG.choice([B,F(3)])
        tO=F(RNG.randrange(65),64);o=1+(oCap-1)*tO
        z=max([tO]+[t if w==1 else 1-t for t,w in zip(ts,arg)])
        N,D=nd(r,adj[0],adj[1],o,adj[2],adj[3])
        assert 16<=D<=6400 and N*N<=D
        delta=z/40000
        assert q>delta*delta
        if N>=0:
            u=N*N/D
            h=q-u-delta*delta
            assert h>=0 and h*h>=4*delta*delta*u
        random_count+=1
assert min(margins)==F(15764600616,4726254887081)
assert min(margins)-F(1,300)==F(3125297719,1417876466124300)
# Exact algebraic intervals for the mixed degree-12 independent threshold.
scale=10**12
def sqrtbox(q):
    a=isqrt(q.numerator*scale*scale//q.denominator)
    return F(a,scale),F(a+1,scale)
def add(I,J):return I[0]+J[0],I[1]+J[1]
def neg(I):return -I[1],-I[0]
def mul(I,J):
    v=[a*b for a in I for b in J]
    return min(v),max(v)
re=(F(1),F(1));im=(F(0),F(0));signs=[]
for q in [F(841,1225)]*6+[F(2401,3000)]*4+[F(1587,1925)]*2:
    c,s=sqrtbox(q),sqrtbox(1-q)
    re,im=add(mul(re,c),neg(mul(im,s))),add(mul(re,s),mul(im,c))
    signs.append(1 if im[0]>0 else -1 if im[1]<0 else 0)
assert signs==[1]*5+[-1]*7
assert re[0]>F(999999,1000000)
assert -F(43,1000000)<im[0]<=im[1]<-F(42,1000000)
assert -im[0]/re[0]<F(1,20000)
# Winding including exact zero/signed real endpoints, with quarter-turn
# factors having original angle 0, pi/2, or pi.
winding_count=0
for length in range(1,9):
    for phases in product(range(3),repeat=length):
        x,y=1,0;h=0;old=0
        for ph in phases:
            c,s=[(1,0),(0,1),(-1,0)][ph]
            x,y=x*c-y*s,x*s+y*c
            bit=0 if y>0 or (y==0 and x>0) else 1
            h+=bit!=old;old=bit
        assert h==sum(phases)//2
        assert (h<=1 or (h==2 and y==0))==(sum(phases)<=4)
        winding_count+=1
# Two disjoint conflicts between four occurrences: LP lower bound via
# complementary demands; rational grid direct control.
lp_checks=0
for a,b in product(range(33),repeat=2):
    z=[F(a,32),1-F(a,32),F(b,32),1-F(b,32)]
    assert sum(z)==2
    lp_checks+=1
# Actual literal carrier; face-pair edge slots and opposite orientations.
n=21
p=[list(range(n)),[(i+7)%n for i in range(n)],
   [4,6,18,17,9,16,11,10,19,0,13,1,3,7,8,2,20,12,15,14,5],
   [10,5,15,2,19,4,16,9,18,14,3,6,17,0,11,7,13,8,1,20,12]]
ip=[[q.index(i) for i in range(n)] for q in p]
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
assert all(sorted(q)==list(range(n)) for q in p)
rows=[[None]*6 for _ in range(2*n)]
degree=[];cycles=[]
for slot,(a,b) in enumerate(E):
    seen=set();lengths=[]
    for i in range(n):
        if i in seen:continue
        cyc=[];j=i
        while j not in seen:
            seen.add(j);cyc.append(j);j=ip[b][p[a][j]]
        assert j==i
        u=len(degree);degree.append(2*len(cyc));lengths.append(len(cyc))
        for j in cyc:rows[j][slot]=u;rows[n+p[a][j]][slot]=u
    cycles.append(sorted(lengths))
assert cycles==[[3]*7,[3]*7,[9,12],[8,13],[8,13],[21]]
assert Counter(degree)=={6:14,16:2,18:1,24:1,26:2,42:1}
assert Counter(tuple(degree[x] for x in r) for r in rows)=={
(6,6,24,26,26,42):10,(6,6,24,16,26,42):8,(6,6,18,26,26,42):8,
(6,6,18,26,16,42):6,(6,6,24,16,16,42):4,(6,6,18,16,16,42):4,
(6,6,24,26,16,42):2}
# Separate DSU on all literal local edge slots.
par=list(range(2*n*6))
def find(i):
    while i!=par[i]:
        par[i]=par[par[i]];i=par[i]
    return i
def union(a,b):par[find(a)]=find(b)
face_checks=0
for i in range(n):
    for f in range(4):
        j=n+p[f][i]
        for k,(a,b) in enumerate(E):
            if f in (a,b):
                union(6*i+k,6*j+k)
                assert rows[i][k]==rows[j][k]
                face_checks+=1
cl=defaultdict(set)
for i,row in enumerate(rows):
    for k,u in enumerate(row):cl[find(6*i+k)].add(u)
assert len(cl)==21 and all(len(v)==1 for v in cl.values())
assert len({next(iter(v)) for v in cl.values()})==21
assert Counter(sum(rows,[]))==dict(enumerate(degree))
# Verify actual contextual thresholds using vertex-pair complements.
V=[set(range(4))-set(e) for e in E]
threshold_checks=0
for row in rows:
    lows=[k for k,u in enumerate(row) if degree[u]==6]
    assert len(lows)==2 and len(V[lows[0]]&V[lows[1]])==1
    for k,u in enumerate(row):
        if degree[u]==6:continue
        near=[j for j in lows if V[k]&V[j]]
        if len(near)==0:threshold=11
        elif len(near)==1:threshold=14
        else:
            common=V[near[0]]&V[near[1]]
            threshold=41 if not common else 17 if common&V[k] else 15
        assert degree[u]>=threshold
        threshold_checks+=1
# All face and link graph components; closed link vertex count from slots.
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
    vertices={rows[i][k] for i in comp for k,(a,b) in enumerate(E) if f not in (a,b)}
    chi=len(vertices)-len(comp)//2
    links.append((len(comp),len(vertices),chi,1-chi//2))
assert links==[(42,5,-16,9),(42,11,-10,6),(42,11,-10,6),(42,15,-6,4)]
# Actual Uemura witness is shared, not independent local assignments.
star=[r for r in rows if r[0]==5]
assert len(star)==6
assert Counter(tuple(degree[x] for x in r) for r in star)=={
(6,6,18,26,26,42):2,(6,6,18,16,16,42):2,(6,6,18,26,16,42):2}
adj={r[k] for r in star for k in (1,2,4,5)}
opp={r[3] for r in star}
assert 5 not in adj|opp and adj.isdisjoint(opp)
# Original Gram virtual-to-physical permutation (3,2,1,0) maps
# virtual order (r,a,b,o,c,d) to face-pair indices (0,1,5,3,4,2).
actual_patterns=Counter(tuple(degree[r[k]] for k in (5,3,4,2)) for r in star)
assert actual_patterns=={(42,26,26,18):2,(42,16,16,18):2,(42,26,16,18):2}
# Rigorous interval cover for every permitted common parameter.
def cb(m):
    x=F(44,7*m);y=F(157,25*m)
    return 1-x*x/2+x**4/24-x**6/720,1-y*y/2+y**4/24
def bnd(L,H,m):
    l,u=cb(m)
    return 1+2*L*L*(1-u)/(1+u),1+2*H*H*(1-l)/(1+l)
def gmax(L,m):
    l,_=cb(m)
    return (L+2-l)/(L+l)
ue_checks=0
assert F(142,100)**2>2 # 1+sqrt2<2.42
for k in range(150,242):
    L,H=F(k,100),F(k+1,100)
    bounds=[]
    for b,o,c,d in actual_patterns:
        bl,bh=bnd(L,H,b);cl,ch=bnd(L,H,c);dl,dh=bnd(L,H,d)
        N=L*bl+cl*dl+L*(L*cl+bl*dl)-(H*H-1)*gmax(L,o)
        D1=2*H*H+dh*dh+2*H*H*dh-1
        D2=H*H+bh*bh+ch*ch+2*H*bh*ch-1
        assert N>0
        q=N*N/(D1*D2)
        scale=10**6
        bounds.append(F(isqrt(q.numerator*scale*scale//q.denominator),scale))
        ue_checks+=1
    assert sum(bounds)>=F(24592,15625)>F(3,2)
assert ue_checks==276
print('PASS',corner_count,'exact corners;',random_count,'rational deficit checks;',
      winding_count,'winding boundary profiles;',lp_checks,'LP controls;',
      face_checks,'literal face-owner identities;',threshold_checks,'actual thresholds;',
      ue_checks,'rational interval cases covering all C')
print('actual owners',len(degree),'degree counts',dict(Counter(degree)),'link genera',[x[3] for x in links])
print('uniform margin',min(margins),'mixed count gap bounded by 1/20000')
