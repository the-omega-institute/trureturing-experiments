"""Exact physical six-outcome rank-six algebraic 3-UM, in Z[zeta_12]."""
from itertools import product
n=r=6
L=((0,1,2,3,4,5),(1,0,3,2,5,4),(2,4,0,5,1,3),
   (3,5,4,0,2,1),(4,3,5,1,0,2),(5,2,1,4,3,0))
F=((0,1,2,3,4,5),(5,4,2,3,1,0),(3,4,1,5,0,2),
   (2,1,4,5,0,3),(0,1,3,4,2,5),(2,1,0,4,5,3))
E=((1,1,1,1,1,1),(2,2,2,2,0,0),(2,0,2,2,0,2),
   (2,0,2,2,2,0),(0,0,0,0,0,0),(0,0,0,0,0,0))
# zeta12^4 - zeta12^2 + 1 = 0. Integer arithmetic only.
zero=(0,0,0,0);one=(1,0,0,0);z=(0,1,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def scale(a,k):return tuple(x*k for x in a)
def mul(a,b):
 c=[0]*7
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 for i in range(6,3,-1):
  c[i-2]+=c[i];c[i-4]-=c[i]
 return tuple(c[:4])
root=[one]
for i in range(1,13):root.append(mul(root[-1],z))
assert root[12]==one
def powz(k):return root[k%12]
def conj(a):
 out=zero
 for i,x in enumerate(a):out=add(out,scale(powz(-i),x))
 return out
assert conj(z)==powz(-1)
def mat(rows,cols,fn):return [[fn(i,j)for j in range(cols)]for i in range(rows)]
def eye(d,k=1):return mat(d,d,lambda i,j:scale(one,k)if i==j else zero)
def adj(A):return mat(len(A[0]),len(A),lambda i,j:conj(A[j][i]))
def msum(A,B):return mat(len(A),len(A[0]),lambda i,j:add(A[i][j],B[i][j]))
def mm(A,B):
 out=mat(len(A),len(B[0]),lambda i,j:zero)
 for i in range(len(A)):
  for k,c in enumerate(A[i]):
   if c==zero:continue
   for j,d in enumerate(B[k]):
    if d!=zero:out[i][j]=add(out[i][j],mul(c,d))
 return out
def block(A,i,j):return [row[j*r:(j+1)*r]for row in A[i*r:(i+1)*r]]
# Latin and both kinds of Fourier permutations.
for a in range(n):assert sorted(L[a])==list(range(n))
for h in range(n):assert sorted(L[a][h]for a in range(n))==list(range(n))
for j in range(n):assert sorted(F[j])==list(range(n))
for h in range(n):assert sorted(F[L[a][h]][a]for a in range(n))==list(range(n))
assert len({tuple((F[j][a]-F[j][0])%n for a in range(n))for j in range(r)})==r
# Literal character phase match and monomial antiphase relation.
inv=[[row.index(j)for j in range(n)]for row in L]
out=[[[L[a][h]for a in range(n)].index(j)for h in range(n)]for j in range(n)]
for a,j,k in product(range(n),repeat=3):
 if j==k:continue
 h=inv[a][k];hp=inv[a][j];ap=out[j][h];app=out[k][hp]
 assert (F[j][a]-F[j][ap]-F[k][app]+F[k][a])%n==0
 assert (E[ap][h]-E[a][h]-E[a][hp]+E[app][hp])%4==2
print('Latin/row/twisted permutations and exact',n*n*(n-1),'phase+antiphase pairs PASS')
# Unnormalized full square block frame matrices. Omega=zeta12^2, i=zeta12^3.
X=mat(n*r,n*r,lambda row,col:powz(2*F[row%r][row//r]*(col//r)) if row%r==col%r else zero)
Y=mat(n*r,n*r,lambda row,col:powz(2*F[row%r][row//r]*(col//r)+3*E[row//r][col%r]) if L[row//r][col%r]==row%r else zero)
assert mm(adj(X),X)==eye(n*r,n)
assert mm(X,adj(X))==eye(n*r,n)
assert mm(adj(Y),Y)==eye(n*r,n)
assert mm(Y,adj(Y))==eye(n*r,n)
Z=mm(adj(X),Y)
for b,c in product(range(n),repeat=2):
 M=block(Z,b,c)
 assert mm(adj(M),M)==eye(r,n)
 assert mm(M,adj(M))==eye(r,n)
print('Both unnormalized 36x36 frames unitary up to factor 6; all 36 relative blocks unitary up to factor 6')
for a,b,c in product(range(n),repeat=3):
 H=mm(mm(block(X,a,b),block(Z,b,c)),adj(block(Y,a,c)))
 assert msum(H,adj(H))==eye(r,2)
 # All anchors: cyclic holonomies with the appropriate same unnormalized scalings.
 H_B=mm(mm(block(Z,b,c),adj(block(Y,a,c))),block(X,a,b))
 H_C=mm(mm(adj(block(Y,a,c)),block(X,a,b)),block(Z,b,c))
 assert msum(H_B,adj(H_B))==eye(r,2)
 assert msum(H_C,adj(H_C))==eye(r,2)
print('PASS 216 literal outcome triples ×3 anchors, exact real-holonomy 2I')
# Direct physical rank-six projectors, clearing their denominators.
# A_a=diag identity block, B_b=X_b X_b*/6, C_c=Y_c Y_c*/6.
A=[mat(n*r,n*r,lambda i,j:one if i==j and i//r==a else zero)for a in range(n)]
XB=[ [row[b*r:(b+1)*r]for row in X]for b in range(n)]
YC=[ [row[c*r:(c+1)*r]for row in Y]for c in range(n)]
B=[mm(V,adj(V))for V in XB]
C=[mm(V,adj(V))for V in YC]
for fam,den in [(A,1),(B,n),(C,n)]:
 total=mat(n*r,n*r,lambda i,j:zero)
 for i,P in enumerate(fam):
  assert adj(P)==P
  assert mm(P,P)==mat(n*r,n*r,lambda j,k:scale(P[j][k],den))
  total=msum(total,P)
  for Q in fam[:i]:assert mm(P,Q)==mat(n*r,n*r,lambda j,k:zero)
 assert total==eye(n*r,den)
for Xs,ds,Ys,dy in [(A,1,B,n),(B,n,A,1),(B,n,C,n),(C,n,B,n),(C,n,A,1),(A,1,C,n)]:
 for P,Q in product(Xs,Ys):
  # (P/ds)(Q/dy)(P/ds) = (P/ds)/n
  left=mm(mm(P,Q),P)
  assert mat(n*r,n*r,lambda i,j:scale(left[i][j],n))==mat(n*r,n*r,lambda i,j:scale(P[i][j],ds*dy))
print('PASS actual physical PVM completeness, idempotence, orthogonality and 216 ordered MUM pair compressions')
# Direct full physical triple identity for all anchors. Compare denominators exactly.
for pa,pb,pc in product(A,B,C):
 for P,dp,Q,dq,R,dr in [(pa,1,pb,n,pc,n),(pb,n,pa,1,pc,n),(pc,n,pa,1,pb,n)]:
  left=mm(mm(P,msum(mm(Q,R),mm(R,Q))),P)
  assert mat(n*r,n*r,lambda i,j:scale(left[i][j],n*n))==mat(n*r,n*r,lambda i,j:scale(P[i][j],2*dp*dq*dr))
print('PASS actual full36 physical algebraic triple compression: 648 exact matrix equalities')
print('VERIFIED genuine six-outcome rank-six algebraic 3-UM on C^36')
