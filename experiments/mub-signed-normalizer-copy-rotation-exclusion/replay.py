import sympy as S
I=S.I;t=1/S.sqrt(2)
D1=S.diag(2,-1,-1)/S.sqrt(6);D2=S.diag(0,1,-1)/S.sqrt(2)
def sym(i,j,imag=False):
 M=S.zeros(3);M[i,j]=I*t if imag else t;M[j,i]=-I*t if imag else t;return M
R=[D1,D2,sym(1,2),sym(0,1),sym(0,2),sym(1,2,True)]
N=[sym(0,1,True),sym(0,2,True)]
assert S.Matrix(6,6,lambda i,j:S.trace(R[i]*R[j]))==S.eye(6)
s,l=S.symbols('s l',nonzero=True,real=True);T=S.diag(1,1,1,s,s,l);K=S.diag(1,1,1,1,1,-1)
a,b=S.Rational(3,5),S.Rational(4,5)
P=S.Matrix([[1,0,0],[0,a,-b],[0,b,a]])
def ad(P):return S.Matrix(6,6,lambda i,j:S.simplify(S.trace(R[i]*P*R[j]*P.T)))
A=ad(P)
assert A.T*A==S.eye(6) and A*T==T*A and A*K==K*A
for H in N:assert (P*H*P.T-sum((S.trace(Nj*P*H*P.T)*Nj for Nj in N),S.zeros(3)))==S.zeros(3)
for e in [0,1]:
 B=T*A*K**e
 assert (B.inv()*B.T-ad(P.T*P.T)).applyfunc(S.simplify)==S.zeros(6)
for P in [S.eye(3),S.diag(-1,1,1),S.diag(1,1,-1),S.diag(-1,1,-1)]:
 A=ad(P)
 assert A*A==S.eye(6)
 for e in [0,1]:
  for ll in [S.Rational(3,5),-S.Rational(3,5)]:
   B=(T*A*K**e).subs({s:S.Rational(4,5),l:ll})
   eig=B.eigenvals()
   pos=sum(m for x,m in eig.items() if x>0)
   if P==S.eye(3):assert pos in [5,6]
   elif P==S.diag(-1,1,1):assert (pos==3)==(ll*(-1)**e<0)
   else:assert (pos==3)==(ll*(-1)**e>0)
print('PASS: exact signed normalizer kernel/range action, inverse transpose identity, sixteen involution signature panels')
