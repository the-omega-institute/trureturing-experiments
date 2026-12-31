from fractions import Fraction as Q
from itertools import product,permutations
from collections import defaultdict
def mat(A):return [[Q(x) for x in r] for r in A]
def mm(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def mv(A,v):return [sum(a*b for a,b in zip(r,v)) for r in A]
def tr(A):return list(map(list,zip(*A)))
def inv(A):
    n=len(A);C=[list(map(Q,r))+[Q(i==j)for j in range(n)]for i,r in enumerate(A)]
    for i in range(n):
        k=next(k for k in range(i,n)if C[k][i]);C[i],C[k]=C[k],C[i]
        c=C[i][i];C[i]=[x/c for x in C[i]]
        for k in range(n):
            if k!=i:
                c=C[k][i];C[k]=[x-c*y for x,y in zip(C[k],C[i])]
    return [r[n:]for r in C]
def traceprod(x,y):return x[0]*y[0]+2*x[1]*y[1]+x[2]*y[2]
def vv(u):a,b=u;return [Q(a*a),Q(a*b),Q(b*b)]
def pd(x):a,b,c=x;return a>0 and a*c>b*b
def poly_mul(a,b):
    z=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def evaluate(f,x,y):
    d=len(f)-1
    return sum(c*x**(d-i)*y**i for i,c in enumerate(f))
def make_f(word):
    n=len(word);f=[Q(1)]
    for i in range(n):
        if word[i]!=word[(i+1)%n]:
            # A finite midpoint, or infinity in the wraparound gap.
            root=[Q(-2*i-1,2),Q(1)] if i<n-1 else [Q(1),Q(0)]
            f=poly_mul(f,root)
    assert len(f) in (1,3,5)
    while len(f)<5:f=poly_mul(f,[Q(1),Q(0),Q(1)])
    if (evaluate(f,1,0)>0)!=(word[0]==0):f=[-x for x in f]
    return f
G=mat([[1,0,0],[0,2,0],[0,0,1]])
Gi=mat([[1,0,0],[0,Q(1,2),0],[0,0,1]])
count=perturbs=alternates=0
for n in range(1,11):
    for word in product(range(2),repeat=n):
        changes=sum(word[i]!=word[(i+1)%n]for i in range(n))
        if changes>=6:
            inds=[i for i in range(n)if word[i]!=word[i-1]][:6]
            assert len(inds)==6 and all(word[inds[i]]!=word[inds[(i+1)%6]]for i in range(6))
            alternates+=1
            continue
        f=make_f(word)
        T=mat([[0,f[3],f[4]],[0,0,0],[f[0],f[1],f[2]]])
        A=[];B=[]
        for i,w in enumerate(word):
            u=(1,i);z=(-i,1)
            a=vv(u);b=vv(z)
            direct=traceprod(b,mv(T,a))
            assert direct==evaluate(f,*u)
            assert (direct>0)==(w==0)
            if w==0:A.append(a)
            else:B.append(b)
            count+=1
        if n<=7:
            eps=Q(1,2)
            for k in range(100):
                L=[[Q(i==j)+eps*T[i][j]for j in range(3)]for i in range(3)]
                try:Li=mm(mm(Gi,tr(inv(L))),G)
                except StopIteration:eps/=2;continue
                AA=[mv(L,a)for a in A];BB=[mv(Li,b)for b in B]
                if all(pd(x)for x in AA+BB):break
                eps/=2
            else:raise AssertionError('strict perturbation failed')
            assert all(traceprod(a,b)==traceprod(AA[i],BB[j])for i,a in enumerate(A)for j,b in enumerate(B))
            perturbs+=1
# Exact alternating order signed inner product determinant terms.
S=[[Q(t-s)for s in (1,3,5)]for t in (0,2,4)]
signs=[];vals=[]
for p in permutations(range(3)):
    sign=(-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))
    val=sign*S[0][p[0]]*S[1][p[1]]*S[2][p[2]]
    signs.append(val>0);vals.append(val)
assert sum(signs)==1 and sum(vals)==0
# Squareclass parity elimination after row/column normalization.
class_checks=0
for u,v,w,z in product(range(8),repeat=4):
    C=[[0,0,0],[0,u,v],[0,w,z]]
    terms=[C[0][p[0]]^C[1][p[1]]^C[2][p[2]]for p in permutations(range(3))]
    if len(set(terms))==1:assert (u,v,w,z)==(0,0,0,0)
    class_checks+=1
# Exact congruence-transfer test: rationalize scaled S via row/col ratio.
# Scaling S by nonzero real d_i,e_j cancels in normalized cross-ratio,
# so test the rationalized matrix and actual rational vector lifts.
D=[1/S[i][0]for i in range(3)];E=[S[0][0]/S[0][j]for j in range(3)]
SS=[[D[i]*S[i][j]*E[j]for j in range(3)]for i in range(3)]
U0=[[Q(1),Q(t)]for t in (0,2,4)]
V0=[[Q(-s),Q(1)]for s in (1,3,5)]
U=[[D[i]*x for x in U0[i]]for i in range(3)]
V=[[E[i]*x for x in V0[i]]for i in range(3)]
assert mm(U,tr(V))==SS
L=mat([[2,1],[1,1]])
U1=mm(U,tr(L));V1=mm(V,inv(L))
assert mm(U1,tr(V1))==SS
A=[[x/(D[i]**2)for x in vv(u)]for i,u in enumerate(U1)]
B=[[x/(E[i]**2)for x in vv(v)]for i,v in enumerate(V1)]
assert all(traceprod(A[i],B[j])==S[i][j]**2 for i,j in product(range(3),repeat=2))
# Recover further full-rank row and column via dual rational 3x3 systems.
x=[Q(3),Q(1),Q(2)];y=[Q(4),Q(-1),Q(2)]
assert pd(x) and pd(y)
rhs=[traceprod(x,b)for b in B];rhs2=[traceprod(a,y)for a in A]
assert mv(inv(mm(B,G)),rhs)==x
assert mv(inv(mm(A,G)),rhs2)==y
print('projective contact quartic signs:',count,'strict PSD perturbations:',perturbs,'alternating patterns:',alternates,'squareclass masks:',class_checks,'exact transfer PASS')
