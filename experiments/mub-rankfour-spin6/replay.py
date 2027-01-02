"""Exact independent algebra controls for rank-four five-outcome Spin(6) chart.
No numerical existence claim. Python/SymPy exact only."""
from itertools import combinations,product
from random import Random
import sympy as s
I=s.I
r=s.Rational
E=s.eye(2)
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-I],[I,0]])
Z=s.diag(1,-1)
paulis=[E,X,Y,Z]
pairs=list(combinations(range(4),2))
def simp(M):
 return M.applyfunc(s.simplify) if isinstance(M,s.MatrixBase) else s.simplify(M)
def eq(A,B):
 assert simp(A-B)==s.zeros(*A.shape),(A,B)
def exterior_derivative(A):
 M=s.zeros(6)
 for j,(a,b) in enumerate(pairs):
  for d in range(4):
   if d!=b:M[pairs.index(tuple(sorted((d,b)))),j]+=A[d,a]*(1 if d<b else -1)
   if a!=d:M[pairs.index(tuple(sorted((a,d)))),j]+=A[d,b]*(1 if a<d else -1)
 return M
def wedge_action(U):
 return s.Matrix(6,6,lambda i,j: U.extract(pairs[i],pairs[j]).det())
J=s.zeros(6)
for i,j,sg in [(0,5,1),(1,4,-1),(2,3,1)]:
 J[i,j]=J[j,i]=sg
basis=[]
for i,j,sg in [(0,5,1),(1,4,-1),(2,3,1)]:
 basis += [(s.eye(6)[:,i]+sg*s.eye(6)[:,j])/s.sqrt(2),
           I*(s.eye(6)[:,i]-sg*s.eye(6)[:,j])/s.sqrt(2)]
W=s.Matrix.hstack(*basis)
eq(W.H*W,s.eye(6));eq(J*W.conjugate(),W)
spin=[]
for a,b in product(range(4),repeat=2):
 if (a,b)==(0,0):continue
 H=s.kronecker_product(paulis[a],paulis[b])
 A=I*H
 D=simp(W.H*exterior_derivative(A)*W/2)
 eq(D.T,-D);eq(D,D.conjugate());assert D.rank()==2
 eq(D**3,-D);assert s.trace(D.T*D)==2
 spin.append(D)
assert s.Matrix.hstack(*(M.reshape(36,1) for M in spin)).rank()==15
# Literal Sp2 stabilizer reference and a local SU2xSU2 decomposition
J0=s.diag(s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,1],[-1,0]]))
eq(J0*J0.conjugate(),-s.eye(4))
v0=(s.eye(6)[:,0]+s.eye(6)[:,5])/s.sqrt(2)
for A in [I*s.diag(X,s.zeros(2)),I*s.diag(Y,s.zeros(2)),I*s.diag(Z,s.zeros(2)),
          I*s.diag(s.zeros(2),X),I*s.diag(s.zeros(2),Y),I*s.diag(s.zeros(2),Z)]:
 eq(exterior_derivative(A)*v0,s.zeros(6,1))
 eq(A*J0+J0*A.T,s.zeros(4))
for U in [s.diag(I*X,E),s.diag(I*Y,I*Z),s.diag(s.diag(I,-I),I*X)]:
 eq(U*J0*U.T,J0);eq(wedge_action(U)*v0,v0)
# Local completion with actual rank-four Pauli blocks
count=0
for rr,ss in [(r(1,2),r(1,4)),(r(1,2),r(3,4)),(r(1,3),r(2,3)),(r(1,2),r(1,2))]:
 R0=s.diag(rr,ss)
 P=s.kronecker_product(X,s.diag(s.sqrt(1-rr),s.sqrt(1-ss)))
 Q=s.kronecker_product(Z,s.diag(s.sqrt(rr),s.sqrt(ss)))
 R=Q**2
 A=P+Q; B=P-Q
 eq(A**2,s.eye(4));eq(B**2,s.eye(4));eq(P*Q+Q*P,s.zeros(4))
 for g in [r(1,2),r(1,3)]:
  def phi(t):return (4*t**3-12*t**2+9*t-1-g*g)/(4*t*(1-t)**2)
  if min(phi(rr),phi(ss))<0:continue
  T0s=[s.diag(a*s.sqrt(phi(rr)),b*s.sqrt(phi(ss))) for a,b in product([-1,1],repeat=2)]
  if rr==ss:T0s += [s.sqrt(phi(rr))*X,s.sqrt(phi(rr))*Y,s.sqrt(phi(rr))*(3*X+4*Z)/5]
  for T0 in T0s:
   T=s.kronecker_product(E,T0)
   F=Q.inv()/2-Q
   Cp= -I*g*Q.inv()*P.inv()/2
   C=simp(F+P*T+Cp)
   eq(C.H,C);eq(C**2,s.eye(4));assert s.trace(C)==0
   eq(A*B+B*A+B*C+C*B-A*C-C*A,s.zeros(4))
   eq(I*(A*C*B-B*C*A)/2,g*s.eye(4))
   eq(Ypart:=C-F,P*T+Cp)
   eq((Ypart*P-P*Ypart),-I*g*Q.inv())
   eq(simp((Ypart+P*Ypart*P.inv())/2),P*T)
   count+=1
# exact symbolic scalar numerator and quartic Pfaffian identity
q,g=s.symbols('q g',positive=True)
assert s.expand(4*q*(1-q)*(2-q)-(1-q)-g*g)==4*q**3-12*q*q+9*q-1-g*g
rng=Random(20270102)
panels=0;pfcount=0
J10=s.diag(*([s.Matrix([[0,1],[-1,0]])]*5))
for t in range(40):
 # Basis of R5 embedded in R6; random rational invertible basis
 Xb=s.Matrix(6,5,lambda i,j:r(rng.randrange(-4,5),rng.randrange(1,4)))
 if Xb.rank()<5:continue
 S=s.zeros(5)
 for i,j in combinations(range(5),2):S[i,j]=S[j,i]=rng.randrange(-2,3)
 Yb=Xb*S
 M=s.Matrix.hstack(*(v for i in range(5) for v in (Xb[:,i],Yb[:,i])))
 eq(M*J10*M.T,s.zeros(6));assert M.rank()==5
 bvs=[Xb[:,i]*Yb[:,i].T-Yb[:,i]*Xb[:,i].T for i in range(5)]
 eq(sum(bvs,s.zeros(6)),s.zeros(6))
 for alpha in [list(range(5)),[1,0,0,0,0],[3,3,3,3,3],[rng.randrange(-2,3) for _ in range(5)]]:
  K=s.Matrix(5,5,lambda i,j:S[i,j]*(alpha[i]-alpha[j]))
  eq(sum((alpha[i]*bvs[i] for i in range(5)),s.zeros(6)),Xb*K*Xb.T)
  vals=[]
  for i,j,k,l in combinations(range(5),4):
   pf=K[i,j]*K[k,l]-K[i,k]*K[j,l]+K[i,l]*K[j,k]
   assert K.extract([i,j,k,l],[i,j,k,l]).det()==pf**2
   vals.append(pf);pfcount+=1
  assert (K.rank()<=2)==all(p==0 for p in vals)
 panels+=1
print('PASS: 15 literal Spin(6) bivectors, complete real Lie span, 6 stabilizer generators, 3 unitary controls;',count,'exact local branches;',panels,'Lagrangian rational panels,',pfcount,'Pfaffian checks.')
