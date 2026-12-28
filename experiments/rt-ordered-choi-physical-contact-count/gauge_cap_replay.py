"""Exact rational replay of ordered-Choi gauge rigidity and physical cap obstruction.

No optimizer or floating point arithmetic. The universal statements are proved
in the companion manuscript; these are exhaustive finite checks of the
gauge-floor/graph classification, sparse-support overlap lemma fixtures, and
actual integer cap obstruction.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from random import Random

def connected_sizes(adj):
    unseen=set(range(len(adj)));out=[]
    while unseen:
        todo=[unseen.pop()];size=0
        while todo:
            i=todo.pop();size+=1
            for j in adj[i]&unseen:
                unseen.remove(j);todo.append(j)
        out.append(size)
    return out

# Exhaustive integer-exponent gauge panels; the continuous classification
# uses only equality vs strict inequality of 1 and R=r^-6.
gauge_panels=0; connected_panels=0; exceptional_panels=0; route_checks=0
for r in (F(99,100),F(199,200),F(999,1000)):
    D0=r*r-r+1;t=r**4/D0;U=1/(r*r*D0)
    powers=[r**(-i) for i in range(7)]
    for m in range(4,11):
        for a in combinations_with_replacement(range(7),m):
            if a[0]!=0: continue
            adj=[set() for _ in a];mat=[[F(0)]*m for _ in a]
            for i,j in combinations(range(m),2):
                q=powers[a[j]]/powers[a[i]]
                mat[i][j]=U/q;mat[j][i]=t*q
                assert mat[i][j]>=t and mat[j][i]>=t
                both=mat[i][j]>t and mat[j][i]>t
                assert both==(0<a[j]-a[i]<6);route_checks+=1
                if both:adj[i].add(j);adj[j].add(i)
            special=len(set(a))==1 or set(a)=={0,6}
            sizes=connected_sizes(adj)
            if special:
                assert sizes==[1]*m;exceptional_panels+=1
                order=sorted(range(m),key=lambda i:(-a[i],i))
                assert all(mat[i][j]==U and mat[j][i]==t
                           for i,j in combinations(order,2))
            else:
                assert sizes==[m];connected_panels+=1
            gauge_panels+=1

# Actual finite nonnegative weights/contact supports, exact Gram overlap
# tests use the squared criterion Lij^2 >= c^2 Lii Ljj.
rng=Random(3107);sparse_panels=0;edge_checks=0;nontrivial=0
for s in range(2,7):
    c=1-F(1,2*s**3)
    for trial in range(400):
        m=s+1+rng.randrange(1,8)
        vectors=[]
        for _ in range(30):
            z=[0]*m;S=rng.sample(range(m),rng.randrange(1,s+1))
            for i in S:z[i]=rng.randrange(1,10)
            vectors.append(z)
        # Add a strong shared sparse contact to exercise high-overlap edges.
        S=rng.sample(range(m),s);z=[0]*m
        for i in S:z[i]=10000
        vectors.append(z)
        L=[[sum(z[i]*z[j] for z in vectors) for j in range(m)]for i in range(m)]
        adj=[set() for _ in range(m)]
        for i,j in combinations(range(m),2):
            if L[i][i] and L[j][j] and L[i][j]**2>=c*c*L[i][i]*L[j][j]:
                adj[i].add(j);adj[j].add(i);nontrivial+=1
            edge_checks+=1
        assert max(connected_sizes(adj))<=s
        sparse_panels+=1

# Any ordered upper moment forces ni<nj, ratio nj/ni>=r^-2 and pi_i/pi_j>=r^-2.
# If physical caps admissible, even the weaker condition ni<nj excludes
# ni>r^4 nj, so every W ratio is >=r^-6.
cap_panels=0;cap_checks=0;forbidden_checks=0;feasible_pairs=0
for q in range(100,1001):
    r=F(q-1,q);D0=r*r-r+1;t=r**4/D0;U=1/(r*r*D0)
    D=1+(1-r)**2/D0-t;C=U-t
    assert D==(1-r)*(r+2) and C>2*D
    lower=D*(1+2*r**4)/(1-r**4)
    assert lower==(r+2)*(1+2*r**4)/(1+r+r*r+r**3)>1
    # k=1 is least expensive; k>=1 multiplies route spending.
    lim=int(1/D)
    for nj in range(2,lim+1):
        # Integer indices closest to the forbidden boundary suffice; cap
        # cost is monotone increasing in ni at fixed nj.
        b=int(r**4*nj)+1
        if b<nj:
            assert nj>1/(1-r**4)
            assert D*nj+C*b>1
            forbidden_checks+=1
        # Max possible ni satisfying both actual cost and moment inclusion.
        a=min(nj-1,int(r*r*nj),int((1-D*nj)/C))
        if a>=1:
            assert D*nj+C*a<=1 and F(a,nj)<=r**4
            feasible_pairs+=a
        cap_checks+=1
    cap_panels+=1
print('gauge panels',gauge_panels,'connected forbidden',connected_panels,
      'rotation/constant',exceptional_panels,'route checks',route_checks)
print('sparse Gram panels',sparse_panels,'edge checks',edge_checks,
      'high-overlap actual edges',nontrivial)
print('physical cap panels',cap_panels,'branch-bound checks',cap_checks,
      'forbidden boundary checks',forbidden_checks,
      'admissible integer-pair count under monotonicities',feasible_pairs)
print('PASS')
