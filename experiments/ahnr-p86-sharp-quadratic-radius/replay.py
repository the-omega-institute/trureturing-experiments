from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
# Exact old weighted trace Cheeger and spectral tail.
h=F(1,11)
rho=1-h*h/2
J=8192
tail=3072*rho**J*(F(J+1)/(1-rho)+rho/(1-rho)**2)
assert rho==F(241,242) and tail<F(1,2)
print('PASS rational old jump chain Cheeger and first-contact tail, J=8192')
def fan(L):
    edges=set()
    def edge(i,j):
        assert i!=j
        edges.add(tuple(sorted((i,j))))
    # Old triangle H=0,A=1,B=2; new vertices 3,...,L+2.
    for i,j in combinations(range(3),2):edge(i,j)
    for j in range(1,L+1):
        v=j+2
        if j==1:inc=(0,1,2)
        elif j==2:inc=(0,2,v-1)
        else:inc=(0,v-2,v-1)
        for w in inc:edge(v,w)
    return edges
for L in range(1,1001):
    edges=fan(L)
    D=defaultdict(int)
    for u,v in edges:D[u]+=1;D[v]+=1
    assert D[0]==L+2 and 2<=D[1]<=4 and 2<=D[2]<=4
    assert all(3<=D[v]<=5 for v in range(3,L+3))
    deep=sum(2*j>=L for j in range(1,L+1))
    assert F(deep,9*L+4)>=F(1,26)
    assert 9*L+4==(8*L+4)+L
    # Every arbitrary target degree in its 9-residue cell, with fan N=L+r.
    for rem in range(9):
        d=9*L+4+rem
        L0=(d-4)//9; N=d-(8*L0+4)
        assert L0==L and L<=N<=L+8 and 8*L+4+N==d
        assert F((N+1)//2,d)>=F(1,26)
print('PASS 1000 literal fan graphs and 9000 arbitrary target-degree/residue maps, deep-neighbor probability')
# Exact network Schur elimination of each finite fan. Positive star-mesh.
for L in range(1,41):
    edges=fan(L); W=defaultdict(F)
    for u,v in edges:W[(u,v)]=F(1)
    for v in range(L+2,2,-1):
        incident=[(u if w==v else w,x) for (u,w),x in W.items() if (u==v or w==v) and x>0]
        den=sum(x for u,x in incident)
        assert den>0
        for (u,x),(w,y) in combinations(incident,2):
            i,j=sorted((u,w));W[(i,j)]+=x*y/den
        for u,x in incident:del W[tuple(sorted((u,v)))]
    assert set(W)==set(combinations(range(3),2))
    assert all(F(1)<=v<=F(3) for v in W.values())
print('PASS 40 exact old three-corner trace Schur eliminations, extra conductance <=2')
# Exponential curvature lower sequence from inner Descartes recurrence.
k=[0,1,1]
for j in range(3,1001):k.append(k[-1]+k[-2])
for j in range(1,1001): assert k[j]>=2**((j-1)//2)
for L in range(256,1001):
    j=(L+1)//2
    rad=F(1,2**((j-1)//2))
    # Enough for radial diameter comparison at every deeper disk.
    assert 2*rad<=F(2,8*L+6)
    # R <= (8L+6) radius upper. For all sufficiently large L this is tiny.
    assert (8*L+6)*rad < 1
print('PASS 1000 exact Fibonacci curvature bounds and 745 radial clearance controls')
# Finite discrete renewal occupancy / tail counting identity.
for q in range(1,33):
    weights={1:F(1,2),q+2:F(1,4),2*q+3:F(1,8),3*q+7:F(1,8)}
    assert sum(weights.values())==1
    EL=sum(k*v for k,v in weights.items())
    def occ(M):return sum(k*v for k,v in weights.items() if k>=M)/(EL+1)
    for m in range(1,21):
        lhs=sum(occ(m*n) for n in range(1,max(weights)//m+1))
        rhs=sum(k*(k//m)*v for k,v in weights.items())/(EL+1)
        assert lhs==rhs
print('PASS 640 exact finite stationary-renewal size-biased tail-sum identities')
# Weighted-density summation by parts identity finite controls.
for n in range(1,129):
    Jn=[int(i%3==0 or i%7==1) for i in range(1,n+1)]
    f=[F(1,i+2) for i in range(1,n+1)]
    counts=[]; c=0
    for x in Jn:c+=x;counts.append(c)
    lhs=sum(x*y for x,y in zip(Jn,f))
    rhs=counts[-1]*f[-1]+sum(counts[i]*(f[i]-f[i+1]) for i in range(n-1))
    assert lhs==rhs
print('PASS 128 finite summation-by-parts controls (analytic infinite divergence proven separately)')
