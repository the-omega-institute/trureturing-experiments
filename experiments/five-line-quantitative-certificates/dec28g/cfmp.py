from fractions import Fraction as Q
from itertools import permutations
from random import Random
from collections import Counter
from math import prod

def det(A):
    A=[[Q(x) for x in row] for row in A]; n=len(A); ans=Q(1)
    for i in range(n):
        r=next((j for j in range(i,n) if A[j][i]),None)
        if r is None:return Q(0)
        if i!=r:A[i],A[r]=A[r],A[i];ans=-ans
        q=A[i][i];ans*=q
        for j in range(i+1,n):
            c=A[j][i]/q
            for k in range(i+1,n):A[j][k]-=c*A[i][k]
            A[j][i]=0
    return ans
def rank(A):
    A=[[Q(x) for x in row] for row in A]; n=len(A); m=len(A[0]);i=0
    for k in range(m):
        r=next((j for j in range(i,n) if A[j][k]),None)
        if r is None:continue
        A[i],A[r]=A[r],A[i];q=A[i][k]
        for j in range(i+1,n):
            c=A[j][k]/q
            for l in range(k+1,m):A[j][l]-=c*A[i][l]
            A[j][k]=0
        i+=1
        if i==n:break
    return i
edges=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
frames=[[0,1,2,3,4,5],[1,2,0,4,5,3],[2,1,0,5,4,3],
    [3,1,5,0,4,2],[4,5,0,1,2,3],[5,4,0,2,1,3]]
def gram(x):
    G=[[Q(int(i==j)) for j in range(4)] for i in range(4)]
    for k,(i,j) in enumerate(edges):G[i][j]=G[j][i]=-x[k]
    return G
def minor(G,i,j):return det([[G[k][l] for l in range(4) if l!=j] for k in range(4) if k!=i])
def quantities(x):
    G=gram(x);delta=-det(G); D=[-minor(G,k,k) for k in range(4)]
    dd=[2*(-1)**(i+j)*minor(G,i,j) for i,j in edges]
    return delta,D,dd
def scaledK(x):
    delta,D,dd=quantities(x)
    K=[[Q(0) for j in range(6)] for i in range(6)]
    for i,fr in enumerate(frames):
        r,a,b,o,c,d=[x[j] for j in fr]
        N=a*b+c*d+r*a*c+r*b*d-(r*r-1)*o
        R=r*r+a*a+d*d+2*r*a*d-1
        S=r*r+b*b+c*c+2*r*b*c-1
        dN=[a*c+b*d-2*r*o,b+r*c,a+r*d,1-r*r,d+r*a,c+r*b]
        assert R*S-N*N==(r*r-1)*delta
        for j,v in zip(fr,dN):
            K[i][j]=(N*dd[j]/2-delta*v)*(x[j]*x[j]-1)/(R*S)
        K[i][i]+=N*r*delta/(R*S)
    return K,delta,D

rng=Random(72418); genuine=0; detchecks=0; flat=0; zerolength=0
for k in range(4000):
    # intentionally heterogeneous and some zero slots
    x=[Q(rng.randrange(4,17),4) for _ in range(6)]
    K,d,D=scaledK(x)
    if d<=0:continue
    genuine+=1
    assert det(K)==d**5/prod(D)
    detchecks+=1
    assert all(det([row[:i] for row in K[:i]])>0 for i in range(1,7))
    if 1 in x:zerolength+=1

# Exactly degenerate rational charts: singleton and opposite-wide pair.
for k in range(1,401):
    x=Q(1)+Q(k,80)
    y=(4*x*x+x-1)/(x-1)
    for a in [[x,x,x,y,x,x],[2*x+1,x,x,2*x+1,x,x]]:
        K,d,D=scaledK(a);assert d==0 and rank(K)==1
        flat+=1
    # approach boundary along regular opposite-wide shortening
    a=[2*x+1-Q(1,10**4),x,x,2*x+1-Q(1,10**4),x,x]
    K,d,D=scaledK(a);assert d>0 and det(K)==d**5/prod(D);detchecks+=1

# True oriented 12 tetra incidence from the previous exact carrier.
ps=[[0,1,2,3,4,5],[2,5,4,1,0,3],[4,3,5,2,1,0],[1,4,0,5,3,2]]
owners=[[-1]*6 for _ in range(12)];deg=[]
for k,(a,b) in enumerate(edges):
    f,g=[i for i in range(4) if i not in (a,b)]
    inv={v:u for u,v in enumerate(ps[g])};unseen=set(range(6))
    while unseen:
        i=min(unseen);C=[]
        while i in unseen:unseen.remove(i);C.append(i);i=inv[ps[f][i]]
        j=len(deg);deg.append(2*len(C))
        for u in C:owners[u][k]=owners[6+ps[f][u]][k]=j
assert deg==[6,6,12,12,6,6,12,12]
def add_pullback(M,K,c):
    for i,e in enumerate(c):
        for j,f in enumerate(c):M[e][f]+=K[i][j]
def assembly(y):
    W=[[Q(0) for _ in y] for _ in y];G=[[Q(0) for _ in y] for _ in y]
    ds=[]
    for c in owners:
        K,d,D=scaledK([y[i] for i in c]);ds.append(d)
        assert d>=0
        if d==0:add_pullback(W,K,c)
        else:add_pullback(G,K,c)
    return W,G,ds
A,B,ds=assembly([Q(2),2,5,2,2,2,5,2])
assert Counter(ds)=={Q(0):12} and rank(A)==3
print('all flat',Counter(ds),'rank',rank(A))
for q in [Q(9,4),Q(5,2),Q(3)]:
    try:
        A,B,ds=assembly([Q(2),q,5,2,2,q,5,2])
        assert rank(A)==1 and rank(B)==8 and rank(A+B)==8
        if q==Q(9,4): assert Counter(ds)=={Q(0):3,Q(573,16):6,Q(18975,256):3}
        print('mixed',q,Counter(ds),'ranks',rank(A),rank(B),rank(A+B))
    except AssertionError:raise
print('PASS',genuine,'random genuine',detchecks,'determinants',zerolength,'zero-coordinate',flat,'exact flat rank-one')
