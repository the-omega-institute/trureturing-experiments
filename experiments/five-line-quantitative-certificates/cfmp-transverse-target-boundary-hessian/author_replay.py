#!/usr/bin/env python3
"""Exact controls for CFMP transverse boundaries and weighted Hessian."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from random import Random
RNG=Random(292800)
n=12;p=[list(range(n)),[4,5,6,7,8,9,10,11,0,1,2,3],
         [2,11,9,8,1,7,3,10,6,0,5,4],[9,3,1,2,11,0,8,4,10,5,6,7]]
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
V=[frozenset(range(4))-frozenset(e) for e in E]
ip=[[q.index(i) for i in range(n)] for q in p]
rows=[[None]*6 for _ in range(2*n)];degree=[];colors=[]
for slot,(a,b) in enumerate(E):
    seen=set()
    for i in range(n):
        if i in seen:continue
        cyc=[];j=i
        while j not in seen:seen.add(j);cyc.append(j);j=ip[b][p[a][j]]
        assert j==i
        o=len(degree);degree.append(2*len(cyc));colors.append(slot)
        for j in cyc:rows[j][slot]=o;rows[n+p[a][j]][slot]=o
assert degree==[6]*12+[12]*6
assert colors==[0]*4+[1]*4+[2]*4+[3]*2+[4]*2+[5]*2
assert Counter(sum(rows,[]))==dict(enumerate(degree))
# Actual face owner equalities and separate DSU.
par=list(range(2*n*6))
def find(i):
    while par[i]!=i:
        par[i]=par[par[i]];i=par[i]
    return i
face_checks=0
for i in range(n):
    for f in range(4):
        j=n+p[f][i]
        for k,(a,b) in enumerate(E):
            if f in (a,b):
                par[find(6*i+k)]=find(6*j+k)
                assert rows[i][k]==rows[j][k]
                face_checks+=1
cl=defaultdict(set)
for i,r in enumerate(rows):
    for j,e in enumerate(r):cl[find(6*i+j)].add(e)
assert len(cl)==18 and all(len(v)==1 for v in cl.values())
assert len({next(iter(v)) for v in cl.values()})==18
# Boundary target exact packet certificate and decade strict realization.
X=[362,530,155,444,522,496,418,379,750,198,425,91,255,847,154,655,892,72]
counts=[0]*18;pack=[];margins=[]
for r in rows:
    sums=[X[r[j]]+X[r[j+3]] for j in range(3)]
    j=max(range(3),key=sums.__getitem__)
    gap=sums[j]-max(sums[k] for k in range(3) if k!=j)
    assert gap>0
    margins.append(gap);pack.append(j);counts[r[j]]+=1;counts[r[j+3]]+=1
assert min(margins)==17
assert pack==[2,1,1,1,1,0,2,2,0,0,1,2,0,1,1,2,2,2,1,0,0,2,0,2]
assert counts==[3,2,1,1,2,3,2,1,3,1,4,1,1,6,1,7,8,1]
assert Counter(pack)=={0:7,1:8,2:9}
assert all(1<=q<=d for q,d in zip(counts,degree))
D=max(X)-min(X);e=[x-min(X)+2*D+1 for x in X]
assert D==820 and min(e)==1641 and max(e)==2461
u=[10**x for x in e]
def nd(r,a,b,o,c,d):
    N=a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
    D1=r*r+a*a+d*d+2*r*a*d-1
    D2=r*r+b*b+c*c+2*r*b*c-1
    return N,D1,D2
def slots(selected):
    a,b=sorted(V[selected]);c,d=sorted(set(range(4))-V[selected])
    v=(a,b,c,d)
    return [V.index(frozenset((v[i],v[j]))) for i,j in E]
# For any selected reference edge, actual original order uses physical
# vertex labels, not face-pair order; use explicit permutations.
packet_checks=0
for row,j in zip(rows,pack):
    for selected in (j,j+3):
        ids=slots(selected);assert ids[0]==selected
        N,A,B=nd(*(u[row[z]] for z in ids))
        assert N<0 and N*N>A*B
        packet_checks+=1
# Same color sums for exact impossible target; positive bounds still hold.
bad=[1,4,1,1,2,3,2,1,6,1,1,1,1,6,1,7,8,1]
def color_sum(p):return [sum(p[e] for e,c in enumerate(colors) if c==j) for j in range(6)]
assert color_sum(counts)==color_sum(bad)==[7,8,9,7,8,9]
assert all(1<=v<=d for v,d in zip(bad,degree))
s={i for i,r in enumerate(rows) if r[2]==8}
t={i for i,r in enumerate(rows) if r[0]==1}
overlap=s&t
assert len(s)==len(t)==6 and overlap=={5,9,17,21}
assert bad[8]==6 and bad[1]==4>len(t-s)==2
deficiency=[3*q-d for q,d in zip(counts,degree)]
assert sum(deficiency)==0 and sum(max(x,0) for x in deficiency)==42
# Interior strict-flat root l*: exact original determinant and all raw roles.
z=[6 if i in (0,12) else 2 for i in range(18)]
flat=[];ordinary=[];defects=Counter();color_angle_counts=[Counter() for _ in E]
def raw_tag(N,A,B):
    sq=F(N*N,A*B)
    if N<0 and sq>1:return 'pi'
    if N>0 and sq>1:return 'zero'
    if N<0 and sq==F(4,169):return 'A'
    if N>0 and sq==F(4,81):return 'B'
    if N>0 and sq==F(28,39):return 'C'
    if N>0 and sq==F(4,9):return 'E'
    raise AssertionError((N,A,B,sq))
for t,row in enumerate(rows):
    ds=[]
    for j in range(6):
        ids=slots(j)
        x=[z[row[k]] for k in ids]
        N,A,B=nd(*x)
        delta=F(A*B-N*N,x[0]*x[0]-1)
        ds.append(delta)
        color_angle_counts[j][raw_tag(N,A,B)]+=1
    assert len(set(ds))==1
    de=ds[0];defects[de]+=1
    (flat if de<0 else ordinary).append(t)
assert flat==[0,4,20] and len(ordinary)==21
assert defects=={-441:3,231:12,135:9}
assert set(u for t in ordinary for u in rows[t])==set(range(18))
assert color_angle_counts[0]=={'pi':3,'A':3,'B':9,'E':9}
assert color_angle_counts[3]=={'pi':3,'A':9,'B':3,'E':9}
assert all(color_angle_counts[j]=={'zero':3,'C':12,'E':9} for j in (1,2,4,5))
B0=7;r=F(1,100*B0**4);m=F(1,630000*B0**36)
assert r*m/4==F(1,252000000*B0**40)
assert 30*B0**4*r==F(3,10)
assert F(6)/(1-r)<7 and r<F(1,10)
# Exact original regular metric Hessian factor K. Differentiate polynomial N
# and denominator product at x=(2,...,2) in selected original order.
r=a=b=o=c=d=2
N,A,B=nd(r,a,b,o,c,d);Q=A*B
dN=[a*c+b*d-2*r*o,b+r*c,a+r*d,-(r*r-1),d+r*a,c+r*b]
dA=[2*r+2*a*d,2*a+2*r*d,0,0,0,2*d+2*r*a]
dB=[2*r+2*b*c,0,2*b+2*r*c,0,2*c+2*r*b,0]
dQ=[da*B+A*db for da,db in zip(dA,dB)]
assert (N,A,B,Q-N*N)==(18,27,27,405)
scaled=[-(F(Q*dn)-F(N*dq,2))/Q for dn,dq in zip(dN,dQ)]
assert scaled==[8,-2,-2,3,-2,-2]
K=[[8 if i==j else 3 if (i+3)%6==j else -2 for j in range(6)] for i in range(6)]
def matvec(A,v):return [sum(a*b for a,b in zip(r,v)) for r in A]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def dnorm(v):return sum(d*x*x for d,x in zip(degree,v))
assert matvec(K,[1]*6)==[3]*6
for k in range(3):
    v=[int(i==k)-int(i==k+3) for i in range(6)]
    assert matvec(K,v)==[5*x for x in v]
for k in (1,2):
    v=[int(i%3==k)-int(i%3==0) for i in range(6)]
    assert matvec(K,v)==[15*x for x in v]
assert matvec(K,[1,1,1,0,0,0])==[4]*3+[-1]*3
assert matvec(K,[0,0,0,1,1,1])==[-1]*3+[4]*3
# Assemble exact actual owner pullback, scaled by common positive factor.
G=[[0]*18 for _ in range(18)]
for row in rows:
    for i,e in enumerate(row):
        for j,f in enumerate(row):G[e][f]+=K[i][j]
T=[[F(G[i][j],degree[i]) for j in range(18)] for i in range(18)]
assert all(G[i][j]==G[j][i] for i in range(18) for j in range(18))
def solve(A,b):
    A=[list(map(F,r))+[F(x)] for r,x in zip(A,b)]
    for j in range(len(A)):
        i=next(i for i in range(j,len(A)) if A[i][j])
        A[i],A[j]=A[j],A[i]
        v=A[j][j];A[j]=[x/v for x in A[j]]
        for i in range(len(A)):
            if i==j:continue
            q=A[i][j]
            if q:A[i]=[x-q*y for x,y in zip(A[i],A[j])]
    return [r[-1] for r in A]
Hgroups=[
    [(0,1,2,3)],
    [(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)],
    [(0,)+x for x in permutations([1,2,3])],
    list(permutations(range(4)))]
response_checks=projection_checks=remainder_checks=0
for H in Hgroups:
    maps=[tuple(E.index(tuple(sorted((h[a],h[b])))) for a,b in E) for h in H]
    ts=[min(m[j] for m in maps) for j in range(6)]
    to=[ts[c] for c in colors];ms=Counter(ts)
    def proj(v):
        av={t:sum(degree[e]*v[e] for e in range(18) if to[e]==t)/(24*m) for t,m in ms.items()}
        return [av[t] for t in to]
    for j in range(18):
        v=[F(int(i==j)) for i in range(18)]
        assert proj(matvec(T,v))==matvec(T,proj(v))
        projection_checks+=1
    for _ in range(20):
        f=[F(RNG.randrange(-20,21),20) for _i in range(18)]
        g=proj(f);eta=[x-y for x,y in zip(f,g)]
        h=solve(T,eta)
        assert matvec(T,h)==eta and proj(h)==[0]*18
        assert dnorm(h)*9<=dnorm(eta)
        energy=dot(h,matvec(G,h))
        assert 3*dnorm(h)<=energy<=15*dnorm(h)
        response_checks+=1
        # Exact assembly controls of Taylor remainder bound with K_lip=2,
        # choose each local residual as one coordinate with |r_t|=||h_t||².
        res=[F(0)]*18
        for row in rows:
            norm2=sum(h[e]*h[e] for e in row)
            j=RNG.randrange(6)
            res[row[j]]+=RNG.choice([-1,1])*norm2
        R=[v/d for v,d in zip(res,degree)]
        assert dnorm(R)<=dnorm(h)**2
        assert 24*dnorm(proj(R))<=dnorm(h)**2
        remainder_checks+=1
print('PASS',face_checks,'actual face-owner identities;',packet_checks,'strict decade packet signs;',
      144,'interior local role/defect checks;',projection_checks,'exact weighted commutation basis checks;',
      response_checks,'transverse rational inverse responses;',remainder_checks,'quadratic remainder assembly controls')
print('boundary pair counts',dict(Counter(pack)),'strict gap',min(margins),
      'same-average infeasible overlap',sorted(overlap),
      'interior defects',dict(defects),'ordinary owners covered',18)
