from itertools import permutations, product
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, ceil
from sympy import Matrix, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_form

# Actual degree-m simplicial mapping cylinder and cap; common base vertices
# are the only overlap between the two complexes.
def disk(m, tag):
    triangles=[]
    for k in range(3*m):
        j=k%3
        a=('a',tag,k); aa=('a',tag,(k+1)%(3*m))
        b=('b',0,j); bb=('b',0,(j+1)%3)
        triangles.extend([((a,aa,bb),-1),((a,bb,b),-1),((('z',tag,0),a,aa),1)])
    return triangles
def flags(triangles):
    fs=[]; c=[]
    for tri,sgn in triangles:
        for p in permutations(range(3)):
            a,b,z=(tri[j] for j in p)
            fs.append((frozenset([a]),frozenset([a,b]),frozenset([a,b,z])))
            c.append(sgn*(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))
    assert len(fs)==len(set(fs))
    return fs,c
def rows(Fs):
    R=defaultdict(list)
    for i,f in enumerate(Fs):
        for j in range(len(f)):
            R[j,f[:j]+f[j+1:]].append(i)
    return R
def mat(Fs,R):
    A=zeros(len(R),len(Fs))
    for r,inds in enumerate(R.values()):
        for i in inds:A[r,i]=1
    return A
def snf(A):
    S=smith_normal_form(A,domain=ZZ)
    return [abs(int(S[i,i])) if i<min(S.shape) else 0 for i in range(A.cols)]
def orient_boundary_vector(R,c):
    return {key:sum(c[i] for i in ids) for key,ids in R.items() if sum(c[i] for i in ids)}
F1,c1=flags(disk(1,1)); F2,c2=flags(disk(2,2))
R1,R2=rows(F1),rows(F2)
b1=orient_boundary_vector(R1,c1); b2=orient_boundary_vector(R2,c2)
assert b1 and set(b1)==set(b2)
assert all(b2[k]==2*b1[k] for k in b1)
assert all(all(v[0]=='b' for face in k[1] for v in face) for k in b1)
Fs=F1+F2; R=rows(Fs); A=mat(Fs,R)
g=[2*a for a in c1]+[-b for b in c2]
assert A*Matrix(g)==zeros(A.rows,1)
assert set(g)=={-2,-1,1,2} and gcd(*g)==1
S=snf(A); assert S.count(0)==1 and S.count(1)==len(g)-1
print('factor literal flags/rows/kernel',len(Fs),len(R),Counter(g),'SNF',Counter(S))

# Actual 6-way top simplices and all six deletion marginals, disjoint
# block colors are coordinate positions; re-tag vertices as well.
def relabel(f,block):
    return tuple(frozenset((block,v) for v in cell) for cell in f)
joined=[relabel(f,0)+relabel(h,1) for f in Fs for h in Fs]
Rj=rows(joined)
G=[u*v for u in g for v in g]
Q=4
a=G.index(Q); b=G.index(-Q)
z=[3]*len(G); z[a]=-1; z[b]=2
x=[F(u)+F(3,8)*v for u,v in zip(z,G)]
assert min(x)>0
margins=[]
for key,ii in Rj.items():
    # row sums of x and z match exactly; g is annihilated.
    assert sum(G[i] for i in ii)==0
    target=sum(z[i] for i in ii)
    assert target>0 and sum(x[i] for i in ii)==target
    margins.append(target)
# Actual row counts and leg correspondence; singleton / sparse incidences
# are not declared support assumptions for the full table.
assert len(Rj)==2*len(R)*len(Fs)
assert sum(map(len,Rj.values()))==6*len(joined)
assert len(joined)==len(G)
# Verify pairwise compatible overlaps directly, for all pairs of deleted colors.
pairs=0
for i,j in permutations(range(6),2):
    if i>j:continue
    L=defaultdict(int); H=defaultdict(int)
    for (k,ft),v in zip(Rj.keys(),margins):
        if k not in (i,j):continue
        other=j if k==i else i
        idx=other-int(other>k)
        key=ft[:idx]+ft[idx+1:]
        (L if k==i else H)[key]+=v
    assert L==H
    pairs+=len(L)
print('literal join flags, rows, incidences, compatible overlaps',len(joined),len(Rj),6*len(joined),pairs)
# Exact all-scale interval counts, exercised against the actual first join.
for m in range(1,13):
    feasible=[]
    for s in range(-1,2*m+2):
        if all(m*u+s*v>=0 for u,v in zip(z,G)):
            feasible.append(s)
    exact=list(range(ceil(F(m,Q)),int(F(2*m,Q))+1))
    assert feasible==exact and bool(feasible)==(m>=2)
# Every conductor C, choose Q a tensor power 2^t > C(C-1)
# and k=ceil(Q/C). We need not materialize exponentially large joins.
count=0
for C in range(2,151):
    Q=1
    while Q<=C*(C-1): Q*=2
    k=ceil(F(Q,C))
    assert k>=2 and F(Q,k)<=C and F(Q,k)>C-1
    for m in range(0,3*C+1):
        lower=ceil(F(m,Q)); upper=int(F(k*m,Q))
        assert (lower<=upper)==(m==0 or m>=C)
        count+=1
print('exact all-scale semigroup finite panels',count)
print('PASS')
