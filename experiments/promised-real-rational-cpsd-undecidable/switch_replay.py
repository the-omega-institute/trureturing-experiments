from fractions import Fraction as F
from itertools import permutations
import sympy as s
x=s.symbols('x');p=s.Poly(5*x**6-30*x**4+45*x*x-4*x-13,x);q=s.Poly(5*x**6-30*x**4+45*x*x-4*x-7,x)
f=s.Poly(x**6+x**4+2*x*x+2*x+3,x,modulus=7);assert f==s.Poly(p,x,modulus=7).monic();r=s.Poly(x,x,modulus=7)
for k in range(1,4):
 r=(r**7).rem(f);assert s.gcd(f,r-s.Poly(x,x,modulus=7)).degree()==0
 print('mod7 Frobenius residue',k,r.as_expr())
PI=[(-1885269,-1885268),(-1482542,-1482541),(-544133,-544132),(716240,716241),(1190113,1190114),(2005588,2005589)]
QI=[(-1743734,-1743733),(-1696474,-1696473),(-367097,-367096),(483120,483121),(1355403,1355404),(1968778,1968779)]
for poly,boxes in [(p,PI),(q,QI)]:
 for a,b in boxes:assert poly.eval(s.Rational(a,1000000))*poly.eval(s.Rational(b,1000000))<0
assert PI[-1][0]>2000000 and all(-2000000<a<b<2000000 for a,b in [*PI[:5],*QI])
# Exact interval arithmetic. Fix weight of second p-root to 1/10.
class I:
 def __init__(self,a,b=None):self.a=F(a);self.b=F(a if b is None else b)
 def __add__(self,v):
  if not isinstance(v,I):v=I(v)
  return I(self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,v):return self+-v if isinstance(v,I) else self+(-F(v))
 def __mul__(self,v):
  if not isinstance(v,I):v=I(v)
  z=[self.a*v.a,self.a*v.b,self.b*v.a,self.b*v.b];return I(min(z),max(z))
 __rmul__=__mul__
 def __pow__(self,n):
  z=I(1)
  for _ in range(n):z=z*self
  return z
 def __repr__(self):return f'[{float(self.a):.9f},{float(self.b):.9f}]'
def det(A):
 n=len(A);z=I(0)
 for P in permutations(range(n)):
  v=I((-1)**sum(P[i]>P[j] for i in range(n) for j in range(i+1,n)))
  for i,j in enumerate(P):v=v*A[i][j]
  z=z+v
 return z
def C5(t):return t**5-5*t**3+5*t
rs=[I(F(a,10**6),F(b,10**6)) for a,b in PI[:5]]
C=[[I(1),t,t*t,C5(t)] for t in rs]
target=[I(1),I(F(-1,57)),I(F(257,190)),I(F(106,285))]
b=[target[i]-F(1,10)*C[1][i] for i in range(4)]
V=[[C[j][i] for j in [0,2,3,4]] for i in range(4)];D=det(V)
nums=[det([[b[i] if j==k else V[i][j] for j in range(4)] for i in range(4)]) for k in range(4)]
assert (D.a>0 and all(a.a>0 for a in nums)) or (D.b<0 and all(a.b<0 for a in nums))
print('p exact Cramer sign intervals',D,nums)
# Q algebra multiplication T, trace form. Positive definite because q has six distinct roots in(-2,2).
T=s.zeros(6);co=s.Poly(q.as_expr()/5,x).all_coeffs()
for i in range(5):T[i+1,i]=1
for i in range(6):T[i,5]=-co[6-i]
assert 5*T**6-30*T**4+45*T**2-4*T-7*s.eye(6)==s.zeros(6)
L=[T**i for i in range(12)]
B=s.Matrix(6,6,lambda i,j:s.trace(L[i+j]));C=s.Matrix(6,6,lambda i,j:s.trace(L[i+j+1])/2)
Q=B.row_join(C).col_join(C.row_join(B));U=s.zeros(6).row_join(-s.eye(6)).col_join(s.eye(6).row_join(T))
X=U+U.inv();S=8*s.eye(12)-X*X
assert U.T*Q*U==Q and S.T*Q==Q*S and U*S==S*U
assert all(Q[:i,:i].det()>0 for i in range(1,13))
assert all((Q*S)[:i,:i].det()>0 for i in range(1,13))
assert U**6+U**-6==F(4,5)*X-F(3,5)*s.eye(12)
assert s.trace(S*S)==456
mom={d:F(s.trace(S*S*U**d),456) for d in [0,1,2,5,6,7,12]}
print('q real invariant norm and trace moments',mom)
assert mom[1]==F(1,114) and mom[2]==(F(257,190)-2)/2 and mom[5]==F(53,285)
# Gram contact sign twist on J vs powers; p branch same from recurrence.
pm={0:F(1),1:F(-1,114),2:mom[2],5:mom[5]}
a,b0=F(4,5),F(3,5);ex=F(-1,57);ex2=F(257,190);ec5=F(106,285)
pm[6]=(a*ex+b0)/2;pm[7]=(a*ex2+b0*ex-ec5)/2;pm[12]=(a*a*ex2+2*a*b0*ex+b0*b0-2)/2
assert all(pm[d]==(-mom[d] if d in [1,6] else mom[d]) for d in pm)
print('p branch moments:',pm)
# Rational Euclidean embedding: construct R by LDL and explicit bounded four-square search for each rational diagonal.
# Use integer four-squares on numerator*denominator, divide all by denominator.
from math import isqrt
L0,D0=Q.LDLdecomposition(hermitian=False)
def four(n):
 # greedy reduction to three squares, use number of squares via direct search; n might be large.
 for a in range(isqrt(n),max(-1,isqrt(n)-2000),-1):
  r=n-a*a
  for b in range(isqrt(r),max(-1,isqrt(r)-300),-1):
   t=r-b*b
   for c in range(isqrt(t),-1,-1):
    u=t-c*c;d=isqrt(u)
    if d*d==u:return a,b,c,d
 raise ValueError(n)
# Build Gram embedding symbolic rational if explicit four-square numerators modest; use Lagrange for theorem.
print('LDL positive diagonal',list(D0.diagonal()))
assert L0*D0*L0.T==Q and all(v>0 for v in D0.diagonal())
R0=s.zeros(48,12)
for i,v in enumerate(D0.diagonal()):
 N=int(v.p);den=int(v.q);z=four(N*den);assert sum(a*a for a in z)==N*den
 for j,a in enumerate(z):R0[4*i+j,i]=s.Rational(a,den)
 print('four-square',i,z,den)
R=R0*L0.T;assert R.T*R==Q
# Embedding extends all maps by zero off rational support P. Do not confuse Ubar^(-1) with ambient inverse.
P=R*Q.inv()*R.T;Ubar=R*U*Q.inv()*R.T;Uinvbar=R*U.inv()*Q.inv()*R.T;Sbar=R*S*Q.inv()*R.T
assert P.T==P and P*P==P and Ubar.T==Uinvbar and Ubar*Uinvbar==P and Uinvbar*Ubar==P
assert Sbar.T==Sbar and Sbar*P==Sbar and Sbar*Ubar==Ubar*Sbar
assert s.trace(Sbar*Sbar)==456
# positive from invariant form QS, not ambient positive definite (zero complement).
assert all((Q*S)[:i,:i].det()>0 for i in range(1,13))
print('literal 48x12 rational Gram embedding and partial isometry PASS')
