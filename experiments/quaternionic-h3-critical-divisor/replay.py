from fractions import Fraction as F
from random import Random
from itertools import product,combinations
import sympy as S
R=Random(20270102)
def qm(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return (x*X-y*Y-z*Z-w*W,x*Y+y*X+z*W-w*Z,x*Z-y*W+z*X+w*Y,x*W+y*Z-z*Y+w*X)
def qc(a):return (a[0],-a[1],-a[2],-a[3])
def uq():
 x,y,z=[F(R.randrange(-10,11),13) for i in range(3)];n=x*x+y*y+z*z
 return ((1-n)/(1+n),2*x/(1+n),2*y/(1+n),2*z/(1+n))
one=(F(1),F(0),F(0),F(0));ii=(F(0),F(1),F(0),F(0))
def plane(a,b):
 return S.Matrix.hstack(S.Matrix(qm(a,qc(b))),-S.Matrix(qm(qm(a,ii),qc(b))))
def qmat(M):return M.applyfunc(S.Rational)
B=plane(one,one)
def rankmod(A,p):
 try:M=[[int(x.p%p)*pow(int(x.q%p),-1,p)%p for x in row] for row in A.tolist()]
 except ValueError:return None
 r=0
 for j in range(len(M[0])):
  k=next((a for a in range(r,len(M)) if M[a][j]),None)
  if k is None:continue
  M[k],M[r]=M[r],M[k];u=pow(M[r][j],-1,p);M[r]=[a*u%p for a in M[r]]
  for k in range(r+1,len(M)):
   u=M[k][j];M[k]=[(a-u*b)%p for a,b in zip(M[k],M[r])]
  r+=1
  if r==len(M):break
 return r
cnt=0
for trial in range(40):
 p=[uq() for i in range(3)];q=[uq() for i in range(3)]
 C=[plane(p[(m+1)%3],p[(m+2)%3]) for m in range(3)]
 D=[plane(q[(m+1)%3],q[(m+2)%3]) for m in range(3)]
 M=[S.Matrix.hstack(B,C[m]) for m in range(3)]
 if any(k.det()==0 for k in M):continue
 # Reconstruct row relation by exact Schur inverse, verify equals literal plane solve.
 L=[(k.T*k).inv()*k.T*d for k,d in zip(M,D)]
 assert all(k*l==d for k,l,d in zip(M,L,D))
 Z=S.Matrix.hstack(L[0]-L[2],L[1]-L[2])
 # Actual 12×12 mean-zero coefficient -> 12 literal quaternion row map.
 K=S.zeros(12)
 for m in range(3):
  for f,V in enumerate((B,C[m],D[m])):
   for h in range(2):
    fac=1 if m==h else (-1 if m==2 else 0)
    K[4*m:4*m+4,4*f+2*h:4*f+2*h+2]=fac*V
 # Exact determinant identity after elimination of first two family coefficients.
 # Full rank equivalent to det Z; exact proportional factor product det[B,C].
 d0=K.det();d1=Z.det()*S.prod(k.det() for k in M)
 assert d0==d1 or d0==-d1
 # Cleared-polynomial gate matches denominator relation.
 dets=[(k.T*k).det() for k in M]
 As=[(k.T*k).adjugate()*k.T*d for k,d in zip(M,D)]
 W=S.Matrix.hstack(dets[2]*As[0]-dets[0]*As[2],dets[2]*As[1]-dets[1]*As[2])
 assert W.det()==Z.det()*(dets[0]*dets[2])**2*(dets[1]*dets[2])**2
 cnt+=1
print('PASS',cnt,'literal quaternion 12×12/4×4 determinant identities, gate denominator clearings')
# Exact commutator vs Jordan coefficient rotation in cyclic slots.
w=S.sqrt(S.Rational(2,3))
a=[w,-w/2,-w/2];b=[0,w*S.sqrt(3)/2,-w*S.sqrt(3)/2]
for d,dr in ((a,[-x for x in b]),(b,a)):
 for m in range(3):
  r,s=(m+1)%3,(m+2)%3
  assert S.simplify(d[r]-d[s]-S.sqrt(3)*dr[m])==0
print('PASS literal cyclic commutator-to-Jordan common Cartan rotation')
# Profile-shrink ratio monotonicity (symbolic exact, no phase approximation).
a,b,m,lam=S.symbols('a b m l',positive=True)
ratio=(m+lam*(a-m))/(m+lam*(b-m))
assert S.factor(S.diff(ratio,lam)-m*(a-b)/(m+lam*(b-m))**2)==0
u=S.symbols('u',positive=True)
C=S.Rational(2,3)*(1-u)*u**(-S.Rational(2,3))
assert S.simplify(S.diff(C,u)+S.Rational(2,9)*(u+2)/u**S.Rational(5,3))==0
# Explicit continuous triangle construction: with L0=r0>0, u=(r2²-r0²-r1²)/(2r0),
# v²=r1²-u², L2=-L0-L1 gives norm r2² exactly.
r0,r1,r2=S.symbols('r0 r1 r2',positive=True)
u=(r2*r2-r0*r0-r1*r1)/(2*r0);v2=r1*r1-u*u
assert S.expand((r0+u)**2+v2-r2*r2)==0
print('PASS symbolic shrink ratio, shape monotonicity, triangle closure identity')
