from fractions import Fraction as F
from itertools import product
from math import isqrt
Z=(F(0),F(0)); O=(F(1),F(0)); T=(F(0),F(1))
def q(x):return (F(x),F(0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,s):return (a[0]*s,a[1]*s)
def sq(a):return mul(a,a)
def summ(seq):
    z=Z
    for a in seq:z=add(z,a)
    return z
def dot(a,b):return summ(mul(x,y) for x,y in zip(a,b))
def rat(a):
    assert a[1]==0
    return a[0]
def vec(a):return tuple(q(x) if isinstance(x,int) else x for x in a)
V=[vec(x) for x in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(0,1,1),(0,1,-1),(1,0,T),(T,0,-1)]]
L=[V[i] for i in [0,1,2,3,7,6]];R=[V[i] for i in [0,1,2,5,4,8]]
M=[[rat(sq(dot(a,b))) for b in R] for a in L]
assert M==[[1,0,0,0,1,2],[0,1,0,1,1,0],[0,0,1,1,0,1],[1,1,0,1,0,2],[1,0,2,2,1,0],[0,1,1,0,1,1]]
assert all(M[i][j]==(i==j) for i,j in product(range(3),repeat=2))
# Forced rank-one constraints; each annihilator pair independent because
# some opposite anchor sees one but not the other and both factors nonzero.
assert M[3][2]==M[3][4]==0 and M[2][2]>0 and M[2][4]==0 and M[0][4]>0
assert M[4][1]==M[4][5]==0 and M[1][1]>0 and M[1][5]==0 and M[0][5]>0
assert M[0][3]==M[5][3]==0 and M[0][0]>0 and M[5][0]==0 and M[5][1]>0
cross=M[3][3]*M[4][0]/(M[3][0]*M[4][3])
assert cross==F(1,2)
assert not (isqrt(cross.numerator)**2==cross.numerator and isqrt(cross.denominator)**2==cross.denominator)
# Actual outer product trace for all asymmetric factors.
def outer(v,den=F(1)):return [[scale(mul(x,y),1/den) for y in v] for x in v]
def qtraceprod(A,B):return summ(mul(A[i][j],B[j][i]) for i,j in product(range(len(A)),repeat=2))
assert all(rat(qtraceprod(outer(a),outer(b)))==M[i][j] for i,a in enumerate(L) for j,b in enumerate(R))
# Symmetric rational rank-doubling family.
K=((1,1),(1,-1))
W=[[F(2,3)*(i==j)+F(1,6)*K[i][j] for j in range(2)] for i in range(2)]
def mm(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def traceprod(A,B):
    return sum(A[i][j]*B[j][i] for i,j in product(range(len(A)),repeat=2))
def block(a):
    return [[a[0]*(i==j)+a[1]*K[i][j] for j in range(2)] for i in range(2)]
def matlift(P):
    n=len(P)
    B=[[mm(W,block(P[i][j])) for j in range(n)]for i in range(n)]
    return [[B[i//2][j//2][i%2][j%2] for j in range(2*n)]for i in range(2*n)]
assert mm(K,K)==[[2,0],[0,2]]
assert traceprod(W,W)==1
# W positive definite by exact leading principal minors.
assert W[0][0]>0 and W[0][0]*W[1][1]-W[0][1]**2>0
checks=0
for r in range(3,9):
    def basis(i):return tuple(O if i==j else Z for j in range(r))
    VV=[basis(i) for i in range(r)]
    E=[(0,1),(1,2),(0,2)]+[(i,i+1) for i in range(2,r-1)]
    for i,j in E:
        x=list(basis(i)); y=list(basis(j))
        if (i,j)==(0,2):
            x[j]=T;y[i]=T;y[j]=q(-1)
        else:
            x[j]=O;y[i]=O;y[j]=q(-1)
        VV += [tuple(x),tuple(y)]
    N=[rat(dot(x,x)) for x in VV]
    G=[[rat(sq(dot(a,b)))/(N[i]*N[j]) for j,b in enumerate(VV)]for i,a in enumerate(VV)]
    P=[outer(x,n) for x,n in zip(VV,N)]; FF=[matlift(p) for p in P]
    assert len(VV)==3*r
    assert all(G[i][j]==(i==j) for i,j in product(range(r),repeat=2))
    for i,(a,b) in enumerate(E):
        p,q0=r+2*i,r+2*i+1
        assert G[p][q0]==0 and G[a][p]>0 and G[a][q0]>0 and G[b][p]>0 and G[b][q0]>0
        assert all(add(P[p][j][k],P[q0][j][k])==add(P[a][j][k],P[b][j][k]) for j,k in product(range(r),repeat=2))
    # u,w,v,e1, same cross ratio after exact normalization.
    u,v,w=r,r+2,r+4
    assert G[u][v]*G[w][0]/(G[u][0]*G[w][v])==F(1,2)
    assert all(FF[i][a][b]==FF[i][b][a] for i in range(3*r) for a,b in product(range(2*r),repeat=2))
    assert all(traceprod(FF[i],FF[j])==G[i][j] for i,j in product(range(3*r),repeat=2))
    checks+=(3*r)**2
print('asymmetric literal 6x6 verified, 36 exact Gram entries; symmetric rational factors r=3..8:',checks,'Gram entries')
