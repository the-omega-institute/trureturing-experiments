#!/usr/bin/env python3
"""Exact cap-lattice optimizer and mixed triangle-low CFMP carrier controls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random
S,L=F(9,8),F(4,3)
RNG=Random(291231)
def nd(r,a,b,o,c,d):
    N=a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
    D1=r*r+a*a+d*d+2*r*a*d-1
    D2=r*r+b*b+c*c+2*r*b*c-1
    return N,D1*D2
def maxraw(r,caps):
    vals=[]
    for a,b,c,d in product(*[(F(1),v) for v in caps]):
        N,D=nd(r,a,b,F(1),c,d)
        assert D>=16
        if N>=0:vals.append((N*N/D,(a,b,c,d)))
    return max(vals)
cases=[
 (F(3),(F(3),S,S,F(3)),F(361,1450),6),
 (F(3),(F(3),L,L,L),F(2312,9625),6),
 (S,(F(3),F(3),S,S),F(316969,336400),26),
 (S,(F(3),L,L,L),F(2816033,3059425),23),
 (L,(F(3),L,L,F(3)),F(1587,1925),15),
 (S,(F(3),S,S,F(3)),F(11236,12325),22)]
margins=[];box_checks=0
for r,caps,q,n in cases:
    assert maxraw(r,caps)==(q,caps)
    if n==6:m=3*(F(1,4)-q)
    else:
        x=F(44,7*n);P=1-x*x/2+x**4/24-x**6/720
        assert 0<P<1 and P*P>q
        m=F(n,2)*(P*P-q)
    margins.append(m);assert m>F(1,400)
    for _ in range(3000):
        a,b,c,d=[1+(v-1)*F(RNG.randrange(65),64) for v in caps]
        o=1+F(RNG.randrange(129),64)
        N,D=nd(r,a,b,o,c,d)
        assert N<0 or N*N<=q*D
        box_checks+=1
assert min(margins)==F(9,2900)
# Exact uniform-box obstruction polynomial identities and signs.
# At B=7/6 low cross-difference is a cubic in R, so equality at
# four distinct rational arguments verifies the displayed polynomial identity.
for R in map(F,[0,1,2,3]):
    B=F(7,6);t=3-R
    lhs=4*(2*R*B-R+1)**2-(R+1)*(2*R-1)*(R-1+2*B*B)
    rhs=2*t**3-F(46,3)*t*t+F(505,18)*t+F(50,9)
    assert lhs==rhs
# For t in [0,1/2], t²≤t/2, lower polynomial positive.
assert F(505,18)-F(23,3)>0 and F(50,9)>0
# High cross-difference at R=5/2 is cubic in B.
for B in map(F,[0,1,2,3]):
    assert 8*(4*B+1)**2-7*(B+1)*(2*B-1)*(B+F(23,2))==(
        -14*B**3-40*B**2-F(19,2)*B+F(177,2))
B=F(7,6)
assert -14*B**3-40*B*B-F(19,2)*B+F(177,2)==F(20,27)
assert F(3,2)**2>2 # cos²(pi/8)<7/8
# Derivative identities of the pre-squared positive ratios, exact bivariate
# polynomials of bounded degree; independent rational grid identities.
derivative_checks=0
for R,B in product([F(1),F(5,4),F(5,2),F(3)],repeat=2):
    lo=2*R*B-R+1;Dlo=R-1+2*B*B
    hi=2*R*B-B+1;Dhi=B-1+2*R*R
    assert 2*lo*(2*R*Dlo-2*B*lo)==4*lo*(R-1)*(R+B)
    assert 2*hi*(2*B*Dhi-2*R*hi)==2*hi*(B-1)*(2*B+2*R)
    derivative_checks+=2
# Supporting exact grid of two uniform-cap certificate inequalities
# independently of the calculus proof (rational samples are controls only).
uniform_checks=0
for R in [1+F(i,20) for i in range(1,41)]:
    for B in [1+F(i,20) for i in range(1,41)]:
        N,D=nd(R,R,B,F(1),B,R)
        q=N*N/D
        assert q==(2*R*B-R+1)**2/((R+1)*(2*R-1)*(R-1+2*B*B))
        Nh,Dh=nd(B,R,B,F(1),B,R)
        qh=Nh*Nh/Dh
        assert qh==(2*R*B-B+1)**2/((B+1)*(2*B-1)*(B-1+2*R*R))
        assert q>=F(1,4) or qh>F(7,8)
        uniform_checks+=1
# Exact literal pairing and actual quotient edge owners.
n=30
p=[list(range(n)),[(i+10)%n for i in range(n)],
   [19,2,29,15,8,3,9,0,13,12,17,27,6,4,28,5,10,16,14,7,23,11,26,25,22,20,24,21,18,1],
   [4,19,13,23,12,0,21,20,17,22,7,3,27,1,25,6,8,5,2,9,26,15,16,18,11,29,14,24,10,28]]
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
assert cycles==[[3]*10,[3]*10,[3,8,19],[30],[30],[13,17]]
assert degree==[6]*20+[38,6,16,60,60,26,34]
assert Counter(tuple(degree[x] for x in r) for r in rows)=={
(6,6,38,60,60,34):20,(6,6,38,60,60,26):18,
(6,6,16,60,60,34):11,(6,6,16,60,60,26):5,
(6,6,6,60,60,26):3,(6,6,6,60,60,34):3}
# DSU quotient independent from cycle labelling.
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
assert len(cl)==27 and all(len(v)==1 for v in cl.values())
assert len({next(iter(v)) for v in cl.values()})==27
assert Counter(sum(rows,[]))==dict(enumerate(degree))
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
assert links==[(60,4,-26,14),(60,14,-16,9),(60,14,-16,9),(60,22,-8,5)]
# Physical vertex permutation check for every actual selected slot, using
# complement of face-pair labels to avoid the wrong virtual order.
V=[frozenset(range(4))-frozenset(e) for e in E]
virtual=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
cap=[F(3) if d==6 else L if u==22 else S for u,d in enumerate(degree)]
threshold_checks=0;cache={}
for row in rows:
    lows=[k for k,u in enumerate(row) if degree[u]==6]
    assert lows==[0,1] or lows==[0,1,2]
    if len(lows)==3:
        assert len(set.union(*(set(V[j]) for j in lows)))==3
    for selected,u in enumerate(row):
        # All local relabellings allowed; select original physical order.
        a,b=sorted(V[selected]);c,d=sorted(set(range(4))-V[selected])
        perm=(a,b,c,d)
        ids=[V.index(frozenset((perm[i],perm[j]))) for i,j in virtual]
        assert ids[0]==selected
        r=cap[u];adj=tuple(cap[row[ids[j]]] for j in (1,2,4,5))
        key=(r,adj)
        if key not in cache:cache[key]=maxraw(r,adj)[0]
        q=cache[key]
        if degree[u]==6:typ=0 if len(lows)==3 else 1
        elif selected==5 or (selected in (3,4) and len(lows)==3):typ=2
        elif selected in (3,4):typ=3
        elif selected==2:typ=4 if u==22 else 5
        else:raise AssertionError
        _,_,qb,ref=cases[typ]
        assert q<=qb and degree[u]>=ref
        threshold_checks+=1
# Check both uniform-failure stars and actual shared endpoint compatibility.
for owner,expected in [(21,6),(22,16)]:
    st=[r for r in rows if r[2]==owner]
    assert len(st)==expected
    adj={r[k] for r in st for k in (0,1,3,4)}
    opp={r[5] for r in st}
    assert owner not in adj|opp and adj.isdisjoint(opp)
    assert all(degree[r[k]]==6 for r in st for k in (0,1))
    assert all(degree[r[k]]>6 for r in st for k in (3,4,5))
assert F(11236,12325)>F(7,8) # least menu must raise owner22
assert sum(c==L for c in cap)==1 and cap[22]==L
# Finite lattice theorem: independently exhaustive small synthetic monotone
# cap systems vs inflationary one-coordinate least-vector algorithm.
menu_checks=0;infeasible=0
for _ in range(360):
    dim=4;top=2
    matrix=[[0 if i==j else RNG.randrange(3) for j in range(dim)] for i in range(dim)]
    bias=[RNG.randrange(-4,3) for _ in range(dim)]
    def req(i,U):
        return max(0,(sum(matrix[i][j]*U[j] for j in range(dim))+bias[i]+1)//2)
    feasible=[U for U in product(range(top+1),repeat=dim) if all(U[i]>=req(i,U) for i in range(dim))]
    U=[0]*dim;updates=0
    while True:
        bad=[i for i in range(dim) if U[i]<req(i,U)]
        if not bad:
            assert feasible and all(all(U[i]<=V[i] for i in range(dim)) for V in feasible)
            break
        i=RNG.choice(bad)
        if U[i]==top:
            assert not feasible
            infeasible+=1;break
        U[i]+=1;updates+=1
        assert updates<=dim*top
        assert all(all(U[i]<=V[i] for i in range(dim)) for V in feasible)
    menu_checks+=1
print('PASS',96,'corners;',box_checks,'rational box controls;',derivative_checks,'derivative identities;',
      uniform_checks,'uniform cap controls;',face_checks,'literal face-owner identities;',
      threshold_checks,'actual contextual inequalities;',menu_checks,'exhaustive menu systems')
print('infeasible menus',infeasible,'actual cap patterns',len(cache),'owners',len(degree),
      'link genera',[x[3] for x in links],'least raised owner',22,'margin',min(margins))
