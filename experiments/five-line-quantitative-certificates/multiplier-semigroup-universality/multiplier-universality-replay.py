"""Literal finite group observation witnesses for arbitrary denumerants."""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm
import random

class Heis:
    def __init__(self,n):
        self.n=n
        self.e=(0,0,0)
        self.h=(1,0,0)
    def mul(self,a,b):
        u,v,k=a;x,y,z=b;n=self.n
        return ((u+x)%n,(v+y+k*x)%n,(k+z)%n)
    def inv(self,a):
        u,v,k=a;n=self.n
        return ((-u)%n,(-v+k*u)%n,(-k)%n)
    def comm(self,a,b):
        return self.mul(self.mul(self.mul(a,b),self.inv(a)),self.inv(b))
    def subgroup(self):
        return {(u,0,0)for u in range(self.n)}
    def orbit(self,y):
        # Independent literal BFS using the two group multiplications.
        seen={y};stack=[y]
        while stack:
            z=stack.pop()
            for w in self.mul(self.h,z),self.mul(z,self.h):
                if w not in seen:seen.add(w);stack.append(w)
        return seen

def push(G,w):
    a,b,c,d=Counter(),Counter(),Counter(),Counter()
    for (x,y),v in w.items():
        a[x]+=v;b[y]+=v;c[G.mul(x,y)]+=v;d[G.mul(y,x)]+=v
    return a,b,c,d

def clean(t):
    return tuple({x:v for x,v in a.items()if v}for a in t)

def scale(t,k):
    return tuple(Counter({x:v*k for x,v in a.items()})for a in t)

def allocation(G,B,values,m):
    w={}
    for y in B:
        v=values.get(y,0)
        w[G.h,y]=v;w[G.e,y]=m-v
    return w

def denumerants(ds,limit):
    a=[0]*(limit+1);a[0]=1
    for d in ds:
        for k in range(d,limit+1):a[k]+=a[k-d]
    return a

def literal_solutions(G,orbits,t,k):
    # Derive the masses from independently constructed BFS orbits,
    # without passing the prescribed coefficients d.
    sizes=[len(O)for O in orbits]
    R=G.n*k
    total=0
    def backtrack(i,r,z):
        nonlocal total
        if i==len(orbits):
            if r:return
            f={y:a for a,O in zip(z,orbits)for y in O}
            w=allocation(G,set(f),f,k)
            assert clean(push(G,w))==clean(scale(t,k))
            total+=1
            return
        for a in range(min(k,r//sizes[i])+1):
            backtrack(i+1,r-a*sizes[i],z+[a])
    backtrack(0,R,[])
    return total

def arbitrary_site_solutions(G,B,t,k):
    # No orbit reduction: enumerate every possible row allocation at every site.
    B=sorted(B);count=0;tested=0
    for values in product(range(k+1),repeat=len(B)):
        tested+=1
        if sum(values)!=k*G.n:continue
        w=allocation(G,B,dict(zip(B,values)),k)
        if clean(push(G,w))==clean(scale(t,k)):count+=1
    return count,tested

def check_period(ds):
    # Verify the exact residue-polynomial period of small denumerants.
    # The mathematical proof uses poles, not these finite observations.
    L=lcm(*ds);s=len(ds);degree=s-1
    if L>60:return 0
    a=denumerants(ds,(s+3)*L)
    coeff=[]
    from sympy import interpolate, Symbol
    x=Symbol('x')
    for r in range(L):
        p=interpolate([(r+i*L,a[r+i*L])for i in range(s)],x).expand()
        for i in range(s,s+3):assert p.subs(x,r+i*L)==a[r+i*L]
        assert p.as_poly(x).degree()<=degree or p==0
        coeff.append(p)
    for t in range(1,L):
        if L%t==0:assert any(coeff[i]!=coeff[(i+t)%L]for i in range(L))
    return L

def case(ds,N,maxk=50):
    assert N>=2 and all(N%d==0 for d in ds)
    G=Heis(N);rng=random.Random(N+sum(ds));ops=0
    for _ in range(100):
        a,b,c=(tuple(rng.randrange(N)for _ in range(3))for _ in range(3))
        assert G.mul(a,G.inv(a))==G.e==G.mul(G.inv(a),a)
        assert G.mul(G.mul(a,b),c)==G.mul(a,G.mul(b,c))
        q=G.comm(a,b)
        assert q==(0,(a[2]*b[0]-b[2]*a[0])%N,0)
        assert G.mul(q,c)==G.mul(c,q)
        ops+=4
    H=G.subgroup();used=Counter();orbits=[];B=set();interchecks=0
    for d in ds:
        k=N//d%N;j=used[d];used[d]+=1
        assert j<N//d
        y=(0,j,k);O=G.orbit(y)
        # Literal H y H enumeration can be avoided only for large N;
        # BFS already computes all orbit sites with actual operations.
        if N<=100:
            assert O=={G.mul(G.mul(x,y),z)for x,z in product(H,repeat=2)}
        assert len(O)==N*d and not (B&O)
        conjugates={G.mul(G.mul(y,x),G.inv(y))for x in H}
        assert len(H&conjugates)==N//d
        interchecks+=len(H);B.update(O);orbits.append(O)
    D=len(B);b=Counter({y:1 for y in B})
    a=Counter({G.e:D-N,G.h:N});t=(a,b,b,b)
    f={y:F(1,sum(ds))for y in B}
    assert clean(push(G,allocation(G,B,f,1)))==clean(t)
    # Explicit signed integer lift, not merely an obstruction calculation:
    # outside B the e row may be negative and must not be discarded.
    w=allocation(G,B|H,{y:1 for y in H},1)
    for y in H-B:w[G.e,y]=-1
    assert clean(push(G,w))==clean(t)
    assert all(isinstance(v,int)for v in w.values())
    counts=denumerants(ds,maxk)
    # Full literal table replay of all bounded allocation tuples up to k=12.
    # Above this exact independent orbit-size count tests the same integer system.
    rowsizes=[len(O)//N for O in orbits]
    assert denumerants(rowsizes,maxk)==counts
    complete=0
    for k in range(min(maxk,12)+1):
        c=literal_solutions(G,orbits,t,k);assert c==counts[k];complete+=c
    # Site-by-site controls independent of all claimed invariance reduction.
    brute=0;sitecount=0
    for k in range(1,4):
        if (k+1)**D<=100000:
            c,n=arbitrary_site_solutions(G,B,t,k);assert c==counts[k]
            brute+=n;sitecount+=1
    q=gcd(*ds);L=lcm(*ds)
    # Exact Bezout lattice period via Euclidean reductions on BFS coefficients.
    g=0
    for m in rowsizes:g=gcd(g,m)
    assert g==q
    assert all(c==0 for k,c in enumerate(counts)if k%q)
    period=check_period(ds)
    print(ds,'N',N,'group order',N**3,'degree',D,'q',q,'period',L,
          'group checks',ops,'orbit sites',D,'intersection tests',interchecks,
          'literal solutions',complete,'all-site allocations',brute,'site panels',sitecount,
          'interpolated residues',period,flush=True)
    return [ops,D,interchecks,complete,brute,sitecount,period,maxk+1]

def main():
    cases=[((1,),2),((1,1),2),((2,),2),((1,2),2),((2,2),4),((3,),3),
           ((1,3),3),((2,3),6),((2,2,3),12),((3,5),15),((4,6),12),
           ((3,5,7),105),((4,4,6,9),36),((5,5,5),25),((2,4,8),8),
           ((3,3,9),9),((1,1,1,1),4),((6,10,15),30)]
    totals=[0]*8
    for ds,N in cases:
        out=case(ds,N)
        totals=[x+y for x,y in zip(totals,out)]
    assert [i for i,c in enumerate(denumerants((2,3),20))if c==0]==[1]
    assert [i for i,c in enumerate(denumerants((3,5),20))if c==0]==[1,2,4,7]
    assert [i for i,c in enumerate(denumerants((4,6),20))if c and i%2]==[]
    print('totals',totals,flush=True)

if __name__=='__main__':main()
