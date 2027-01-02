from itertools import product, combinations
from random import Random
import sympy as S
Q=S.Rational
R=Random(20270102)
# Rational rank-three exposed DNN ray with exact C5 support, no floats.
V=S.Matrix([[1,0,0],[1,1,-1],[0,1,0],[0,1,1],[1,0,1]])
X=V*V.T;n=X.rows;r=V.rank()
assert r==3 and X.rank()==3 and min(X)>=0
assert X==S.Matrix([[1,1,0,0,1],[1,3,1,0,0],[0,1,1,1,0],[0,0,1,2,1],[1,0,0,1,2]])
Z=[(i,j) for i,j in product(range(n),repeat=2) if X[i,j]==0]
P=S.eye(n)-V*(V.T*V).inv()*V.T
assert P==P.T and P*P==P and P*X==S.zeros(n) and P.rank()==n-r
def flat(B):return list(B)
basis=[]
for i in range(n):
 for j in range(i,n):
  B=S.zeros(n);B[i,j]=1;B[j,i]=1
  basis.append(B)
def L(B):return flat(P*B)+[B[i,j] for i,j in Z]
def Lstar(B):return L(B)+[(B*X).trace()]
M=S.Matrix.hstack(*(S.Matrix(L(B)) for B in basis))
Mstar=S.Matrix.hstack(*(S.Matrix(Lstar(B)) for B in basis))
assert M.rank()==len(basis)-1 and Mstar.rank()==len(basis)
assert M*S.Matrix([X[i,j] for i in range(n) for j in range(i,n)])==S.zeros(M.rows,1)
C=(Mstar.T*Mstar).inv()*Mstar.T
assert C*Mstar==S.eye(len(basis))
K=2*sum(abs(x) for x in C)  # >= sqrt(2)||C||_op
assert K>0
m=min(X[0,0],X[2,2]);gamma=1
T=X.trace(); maxd=max(X[i,i] for i in range(n))
# ||X||_op<=TrX=9; ||X||_F>=1. Exact rational overestimate of geometry constants.
Cx=8*K;Lx=T+n
assert (n-r)*(T+1)+len(Z)*(maxd+1)<=64
radius=min(Q(1),m/2,gamma*m/4,(gamma*m/(8*(Cx+Lx)))**2)
assert radius>0 and radius<=Q(1,4)
print("rational C5 extreme: rank",r,"constraint ranks",M.rank(),Mstar.rank(),"left inverse bound",K,"radius",radius)
# Re-audit exact contraction tangent bounds on actual Gaussian-rational PSD factors.
def gr(m,d,complexity):
 return S.Matrix(m,d,lambda i,j: S.Integer(R.randrange(-3,4))+ (S.I*R.randrange(-3,4) if complexity else 0))
def simp(B):return B.applyfunc(S.expand)
def psd_exact(A):
 A=simp(A)
 assert A==A.H
 return all(S.expand(A.extract(I,I).det()).is_nonnegative for k in range(1,A.rows+1) for I in combinations(range(A.rows),k))
pair_checks=0;order_checks=0;ps_checks=0
for iscomplex in (False,True):
 for d in (2,3,4):
  for trial in range(10):
   mats=[]
   for j in range(4):
    U=gr(d,d,iscomplex)
    mats.append(simp(U.H*U))
   # exact Hermitian contraction, signed permutation involution, including complex phase.
   H=S.zeros(d);H[0,1]=S.I if iscomplex else 1;H[1,0]=S.conjugate(H[0,1])
   for j in range(2,d):H[j,j]=(-1)**j
   assert H==H.H and H*H==S.eye(d)
   Y=S.Matrix(4,4,lambda i,j:S.expand((mats[i]*mats[j]).trace()))
   B=S.Matrix(4,4,lambda i,j:S.re(S.expand((H*mats[i]*mats[j]).trace())))
   assert Y==Y.T and B==B.T and min(Y)>=0
   assert psd_exact(Y+B) and psd_exact(Y-B)
   order_checks+=2
   for i,j in product(range(4),repeat=2):
    assert B[i,j]**2<=Y[i,i]*Y[j,j]
    assert B[i,j]**4<=Y[i,i]*Y[j,j]*Y[i,j]**2
    pair_checks+=1
   # Elementary Powers-Stormer proof, genuinely noncommuting P,Q with known sign(P-Q).
   U=gr(d,d,iscomplex);A=simp(U.H*U)
   vals=[R.randrange(-4,5) for _ in range(d)]
   Dplus=S.diag(*(max(x,0) for x in vals));Dminus=S.diag(*(max(-x,0) for x in vals))
   U1=A+Dplus;U2=A+Dminus
   J=S.diag(*((1 if v>0 else -1 if v<0 else 0) for v in vals))
   Delta=U1-U2;absDelta=Dplus+Dminus
   lhs=S.expand((Delta*Delta).trace())
   mid=S.expand((J*(U1*U1-U2*U2)).trace())
   assert mid==S.expand((absDelta*(U1+U2)).trace()) and lhs<=mid
   ps_checks+=1
print("PASS",pair_checks,"exact trace contact estimates;",order_checks,"DNN tangent Loewner controls;",ps_checks,"Powers-Stormer controls (real and Gaussian complex).")
