#!/usr/bin/env python3
"""Exact orbit-target and beyond-cap-three CFMP controls (standard library only)."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from random import Random
RNG=Random(291233)

# Two-parameter chart. p2=cos(u)^2, c=cos(v), Y=cosh(high length)^2.
def lengths(p2,c):
    D=2*p2+c-1
    assert 0<p2<1 and F(1,2)<c<1 and D>0
    return (p2+c)/D,p2*(c+1)/(D*(2*c-1))
def angles(x,Y):
    Z=x-1+2*Y
    return (x+1)*Y/(Z*(2*x-1)),(x+Y)/Z
def defect(x,Y):
    return (1+x)**2*(2*x+3*Y-1)
chart_checks=reverse_checks=escape_checks=0
for i,j in product(range(1,81),range(1,161)):
    c=F(1,2)+F(i,162);p2=F(j,162);D=2*p2+c-1
    if D<=0:continue
    x,Y=lengths(p2,c)
    assert x>1 and Y>1 and defect(x,Y)>0
    assert angles(x,Y)==(p2,c)
    assert (x<=3 and Y<=9)==(5*p2+2*c>=3 and p2*(c+1)<=9*D*(2*c-1))
    assert 2*p2+c-1==(1-p2)/(x-1)
    chart_checks+=1
for _ in range(6000):
    x=1+F(RNG.randrange(1,1000),RNG.randrange(1,100))
    Y=1+F(RNG.randrange(1,1000),RNG.randrange(1,100))
    p2,c=angles(x,Y)
    assert 0<p2<1 and F(1,2)<c<1 and 2*p2+c-1>0
    assert lengths(p2,c)==(x,Y)
    assert defect(x,Y)>0
    reverse_checks+=1
for c in [F(3,5),F(7,10),F(4,5),F(9,10)]:
    for k in range(2,25):
        D=F(1,2**k);p2=(D+1-c)/2
        x,Y=lengths(p2,c)
        assert x*D==(1+c)/2+D/2
        assert Y*D*(2*c-1)==((1-c*c)+D*(1+c))/2
        escape_checks+=1
for p2 in [F(3,10),F(1,2),F(3,4)]:
    for k in range(2,25):
        delta=F(1,2**k);c=(1+delta)/2;D=2*p2+c-1
        x,Y=lengths(p2,c)
        assert Y*delta==p2*(c+1)/D
        assert x*D==p2+c
        escape_checks+=1

# Exact arithmetic in Q(sqrt D), with direct sign of a+b sqrt D.
class Q:
    def __init__(self,a=0,b=0,D=2):self.a,self.b,self.D=F(a),F(b),D
    def asq(self,o):return o if isinstance(o,Q) else Q(o,0,self.D)
    def __add__(self,o):
        o=self.asq(o);assert self.D==o.D
        return Q(self.a+o.a,self.b+o.b,self.D)
    __radd__=__add__
    def __neg__(self):return Q(-self.a,-self.b,self.D)
    def __sub__(self,o):return self+-self.asq(o)
    def __rsub__(self,o):return self.asq(o)+-self
    def __mul__(self,o):
        o=self.asq(o);assert self.D==o.D
        return Q(self.a*o.a+self.D*self.b*o.b,self.a*o.b+self.b*o.a,self.D)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=self.asq(o);assert self.D==o.D
        z=o.a*o.a-self.D*o.b*o.b;assert z
        return self*Q(o.a/z,-o.b/z,self.D)
    def __rtruediv__(self,o):return self.asq(o)/self
    def __pow__(self,n):
        assert n>=0
        out=Q(1,0,self.D)
        for _ in range(n):out=out*self
        return out
    def __eq__(self,o):
        o=self.asq(o);return (self.a,self.b,self.D)==(o.a,o.b,o.D)
    def sign(self):
        a,b,D=self.a,self.b,self.D
        if not b:return (a>0)-(a<0)
        if not a:return (b>0)-(b<0)
        if (a>0)==(b>0):return (a>0)-(a<0)
        compare=a*a-D*b*b
        assert compare # irrational radical and rational nonzero coefficients
        return ((a>0)-(a<0)) if compare>0 else ((b>0)-(b<0))
    def __lt__(self,o):return (self-o).sign()<0
    def __gt__(self,o):return (self-o).sign()>0
    def __le__(self,o):return (self-o).sign()<=0
for d,D,B in [(8,2,6),(12,3,4)]:
    c=Q(0,F(1,2),D);p2=Q(F(1,4),0,D)
    delta=2*p2+c-1
    x=(p2+c)/delta;Y=p2*(c+1)/(delta*(2*c-1))
    if d==8:
        assert x==Q(F(5,2),F(3,2),2)
        assert Y==Q(F(5,2),F(7,4),2)
        assert x*x==Q(F(43,4),F(15,2),2)
        assert 4<x<5
    else:
        assert x==Q(F(7,4),F(3,4),3)
        assert Y==Q(F(7,8),F(1,2),3)
        assert 3+F(1,25)<x<F(13,4)
    assert Y==(x-1)*(2*x-1)/6
    assert x>3 and Y>F(36,25) and Y<x*x
    p2_,c_=angles(x,Y)
    assert p2_==p2 and c_==c and defect(x,Y)>128
    assert c< F(7,8)
    # Exact perturbation ball constants and cap/positivity checks.
    r=F(1,100*B**4);m=F(1,630000*B**36)
    assert 30*B**4*r==F(3,10)
    assert r*m/4==F(1,252000000*B**40)
    assert B*r<F(1,25) and r<F(1,10)
    assert (F(5) if d==8 else F(13,4))/(1-r)<B
    assert F(10,9)<F(6,5)
assert F(7313,8281)==1-F(44,91)**2/2>F(7,8)
assert 3*F(1,4)<F(7,8)**2
# Actual d8 Hurwitz group in doubled integer coordinates.
U=[]
for i in range(4):
    for s in [-2,2]:
        t=[0]*4;t[i]=s;U.append(tuple(t))
U=sorted(U+list(product([-1,1],repeat=4)))
n=len(U);assert n==24
def mul(a,b):
    w,x,y,z=a;v,i,j,k=b
    p=(w*v-x*i-y*j-z*k,w*i+x*v+y*k-z*j,w*j-x*k+y*v+z*i,w*k+x*j-y*i+z*v)
    assert all(x%2==0 for x in p)
    return tuple(x//2 for x in p)
def inv(a):return a[0],-a[1],-a[2],-a[3]
one=(2,0,0,0)
for a,b in product(U,repeat=2):assert mul(a,b) in U
for a in U:assert mul(a,inv(a))==one
qs=[one,(-1,1,1,1),(-1,1,-1,-1),(-1,-1,1,-1)]
for q in qs[1:]:
    assert mul(mul(q,q),q)==one and q!=one
for i,j in [(1,2),(1,3),(2,3)]:
    a=mul(inv(qs[j]),qs[i])
    assert a[0]==0 and mul(a,a)==(-2,0,0,0) and mul(mul(a,a),mul(a,a))==one
p8=[[U.index(mul(q,u)) for u in U] for q in qs]
assert p8[1]==[15,23,19,16,10,17,11,9,1,20,21,18,5,2,3,22,14,12,6,13,7,4,0,8]
assert p8[2]==[18,13,17,22,23,4,9,12,16,21,3,8,15,20,2,7,11,14,19,0,1,6,10,5]
assert p8[3]==[20,12,22,6,14,16,23,10,19,8,18,2,21,5,15,4,13,0,7,9,17,1,11,3]
p12=[list(range(12)),[4,5,6,7,8,9,10,11,0,1,2,3],[2,11,9,8,1,7,3,10,6,0,5,4],[9,3,1,2,11,0,8,4,10,5,6,7]]
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
face_checks=0;averaging_checks=0
for p,d,should_degree,should_links in [
    (p8,8,{6:24,8:18},[(16,6,2)]*3+[(48,22,2)]*3),
    (p12,12,{6:12,12:6},[(24,6,4)]+[(24,10,2)]*3)]:
    n=len(p[0]);ip=[[q.index(i) for i in range(n)] for q in p]
    assert all(sorted(q)==list(range(n)) for q in p)
    rows=[[None]*6 for _ in range(2*n)]
    degree=[];types=[];cycles=[]
    for slot,(a,b) in enumerate(E):
        seen=set();lengths=[]
        for i in range(n):
            if i in seen:continue
            cyc=[];j=i
            while j not in seen:
                seen.add(j);cyc.append(j);j=ip[b][p[a][j]]
            assert j==i
            owner=len(degree);degree.append(2*len(cyc));types.append(slot);lengths.append(len(cyc))
            for j in cyc:rows[j][slot]=owner;rows[n+p[a][j]][slot]=owner
        cycles.append(sorted(lengths))
    assert all(c==[3]*(n//3) for c in cycles[:3])
    assert all(c==[d//2]*(n//(d//2)) for c in cycles[3:])
    assert Counter(degree)==should_degree
    assert Counter(tuple(degree[u] for u in r) for r in rows)=={(6,6,6,d,d,d):2*n}
    # Independent DSU quotient, actual face edges and no color mismatch.
    par=list(range(2*n*6))
    def find(i):
        while i!=par[i]:
            par[i]=par[par[i]];i=par[i]
        return i
    def union(a,b):par[find(a)]=find(b)
    for i in range(n):
        for f in range(4):
            j=n+p[f][i]
            for k,(a,b) in enumerate(E):
                if f in (a,b):
                    union(6*i+k,6*j+k);assert rows[i][k]==rows[j][k]
                    face_checks+=1
    cl=defaultdict(set)
    for i,row in enumerate(rows):
        for k,u in enumerate(row):cl[find(6*i+k)].add(u)
    assert len(cl)==len(degree) and all(len(v)==1 for v in cl.values())
    assert len({next(iter(v)) for v in cl.values()})==len(degree)
    assert Counter(sum(rows,[]))==dict(enumerate(degree))
    # Independent graph traversal for dual connectivity and vertex links.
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
        for comp in comps(f):
            vertices={rows[i][k] for i in comp for k,(a,b) in enumerate(E) if f not in (a,b)}
            chi=len(vertices)-len(comp)//2
            links.append((len(comp),len(vertices),1-chi//2))
    assert links==should_links
    # Verify occurrence sums and H-orbit Jensen averaging multiplicities
    # exactly for arbitrary actual rational lengths, on singleton, opposite
    # pair (Klein four), triangle/star (S3), and all-slot orbit (S4).
    subgroups=[
      [(0,1,2,3)],
      [(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)],
      [(0,)+t for t in permutations([1,2,3])],
      list(permutations(range(4)))]
    for H in subgroups:
        maps=[tuple(E.index(tuple(sorted((h[a],h[b])))) for a,b in E) for h in H]
        # type index = minimum reference slot in corresponding H orbit.
        type_slot=[min(m[j] for m in maps) for j in range(6)]
        sizes=Counter(type_slot)
        t_owner=[type_slot[s] for s in types]
        for t,m in sizes.items():assert sum(degree[e] for e in range(len(degree)) if t_owner[e]==t)==2*n*m
        for _ in range(25):
            lens=[F(RNG.randrange(1,100),17) for _ in degree]
            alpha={t:F(RNG.randrange(1,100),97) for t in sizes}
            mean={t:sum(degree[e]*lens[e] for e in range(len(degree)) if t_owner[e]==t)/(2*n*m) for t,m in sizes.items()}
            for j in range(6):
                actual=sum(lens[row[m[j]]] for row in rows for m in maps)/(2*n*len(maps))
                assert actual==mean[type_slot[j]]
            target_dot=sum(degree[e]*alpha[t_owner[e]]*lens[e] for e in range(len(degree)))
            assert target_dot==2*n*sum(m*alpha[t]*mean[t] for t,m in sizes.items())
            averaging_checks+=1
    print('literal d',d,'cells',2*n,'owners',len(degree),'links',links)
print('PASS',chart_checks,'target chart points;',reverse_checks,'length round trips;',
      escape_checks,'exact escape identities;',576,'Hurwitz products;',
      face_checks,'actual face-owner equalities;',averaging_checks,'orbit Jensen multiplicity panels')
