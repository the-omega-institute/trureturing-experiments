import sympy as S
from itertools import product
Q=S.Rational
def simp(a):return S.simplify(a)
def ck(a):assert simp(a)==0,a
def rational_matrix(A):assert all(x.is_Rational for x in A)
def psd(A):
 from itertools import combinations
 for k in range(1,A.rows+1):
  for J in combinations(range(A.rows),k):
   assert A.extract(J,J).det()>=0
def outer(v):v=S.Matrix(v);return v*v.T
# Fixed transient active policy, positive multiquadratic Neumann inverse.
C=S.Matrix([[0,S.sqrt(2)/2],[S.sqrt(2)/2,0]])
d=S.Matrix([S.sqrt(2)/2,1])
w=(S.eye(2)-C).inv()*d
assert w.applyfunc(simp)==S.Matrix([2*S.sqrt(2),3])
ck((C*C)[0,0]-Q(1,2))
ck((C*C)[1,1]-Q(1,2))
assert C*C==S.eye(2)/2
for sign in [-1,1]:
 c=C.subs(S.sqrt(2),sign*S.sqrt(2));f=d.subs(S.sqrt(2),sign*S.sqrt(2))
 assert ((S.eye(2)-c).inv()*f-w.subs(S.sqrt(2),sign*S.sqrt(2))).applyfunc(simp)==S.zeros(2,1)
# The fixed policy is actually forced by two polygon upper rows and a lower sum.
# 2^1/2*x1+x2=7 at maximal point; combination of uppers certifies bounds.
W=S.Matrix([[S.sqrt(2),-1],[-1,S.sqrt(2)]])
assert W.inv()==S.Matrix([[S.sqrt(2),1],[1,S.sqrt(2)]])
assert (W.inv()*S.Matrix([1,S.sqrt(2)])).applyfunc(simp)==w.applyfunc(simp)
ck(S.sqrt(2)*w[0]+w[1]-7)
# Exact rational factors for this uncalibrated example with no single-axis columns.
M=S.Matrix([[2,1,2],[1,2,1],[1,2,49]])
AA=[S.diag(Q(1,8),0),S.diag(0,Q(1,9)),S.ones(2)]
BB=[S.Matrix([[16,-12],[-12,9]]),S.Matrix([[8,-12],[-12,18]]),S.Matrix([[16,12],[12,9]])]
for A in AA+BB:rational_matrix(A);psd(A)
assert S.Matrix(3,3,lambda i,j:S.trace(AA[i]*BB[j]))==M
# Free irreducible homogeneous SCC with nontrivial squareclasses, all conjugate PF identities.
C=S.Matrix([[0,S.sqrt(2)/4,Q(1,4)],[S.sqrt(2)/2,0,S.sqrt(2)/4],[1,S.sqrt(2)/2,0]])
w=S.Matrix([1,S.sqrt(2),2])
assert (C*w-w).applyfunc(simp)==S.zeros(3,1)
assert (S.eye(3)-C).rank()==2
for sign in [-1,1]:
 A=C.subs(S.sqrt(2),sign*S.sqrt(2));u=w.subs(S.sqrt(2),sign*S.sqrt(2))
 assert (A*u-u).applyfunc(simp)==S.zeros(3,1)
 assert u.applyfunc(abs)==w
# Actual r=3 free polygon point forced proportions by two cancellation columns.
b=S.Matrix([[1,0,1,1,0],[2,2,1,0,0],[0,1,1,1,0]])
x=S.Matrix([S.sqrt(2),1,S.sqrt(2)])
# q0 on first two; interior q=5 on third; max q=8 on fourth; all-zero fifth.
c=[0,0,5,8,0];M=b.col_join(S.Matrix([c]))
AA=[S.diag(Q(1,2),0,0),S.diag(0,1,0),S.diag(0,0,Q(1,2)),S.ones(3)]
BB=[outer([S.sqrt(2),-S.sqrt(2),0]),outer([0,S.sqrt(2),-S.sqrt(2)]),S.diag(2,1,2),S.Matrix([[2,0,2],[0,0,0],[2,0,2]]),S.zeros(3)]
for A in AA+BB:rational_matrix(A);psd(A)
assert S.Matrix(4,5,lambda i,j:S.trace(AA[i]*BB[j]))==M
# Endpoint and strict-polygon rational completions, including nonsquare diagonal.
panels=[
([18,2,2],2,outer([3,-1,-1])*2),
([8,2,2],32,outer([2,1,1])*2),
([8,2,2],0,outer([2,-1,-1])*2),
([2,3],6,S.Matrix([[2,Q(1,2)],[Q(1,2),3]])),
([2,3,5],0,S.Matrix([[2,0,-2],[0,3,-3],[-2,-3,5]])),
([2,3,5,6],0,S.Matrix([[2,-Q(1,2),-Q(1,2),-1],[-Q(1,2),3,-1,-Q(3,2)],[-Q(1,2),-1,5,-Q(7,2)],[-1,-Q(3,2),-Q(7,2),6]])),
([2,0,3],5,S.diag(2,0,3))]
checks=0
for d,c,B in panels:
 rational_matrix(B);psd(B)
 assert [B[i,i] for i in range(B.rows)]==d and sum(B)==c
 if c==0:assert B*S.ones(B.rows,1)==S.zeros(B.rows,1)
 checks+=1
# A strict-polygon four-coordinate rational PD-on-1-perp control.
B=panels[5][2]
assert B.rank()==3
# Forced zero active-coordinate handling: fourth overall dimension row is independent diagonal.
A=[S.diag(1,0,0),S.diag(0,1,0),S.diag(0,0,1),outer([1,1,0])]
B=[S.diag(1,1,7),S.diag(0,0,4),S.Matrix([[1,1,0],[1,1,0],[0,0,9]])]
for U in A+B:psd(U)
assert S.Matrix(4,3,lambda i,j:S.trace(A[i]*B[j]))==S.Matrix([[1,0,1],[1,0,1],[7,4,9],[2,0,4]])
print('PASS exact fixed transient and free Perron controls, 9+20+12 real/rational trace identities,',checks,'endpoint/strict PSD panels, zeros.')
