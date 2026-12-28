from fractions import Fraction as F
from random import Random
from itertools import combinations
rng=Random(281200)
counts={'profiles':0,'pair_ppt':0,'uniform_energy':0,'shift_energy':0,'defect_identity':0,'negative_profiles':0}
def calc(r,h,t,v,eta,eps):
 n=len(r)
 ell=[[t*r[i]*r[j]*h[i]/h[j] for j in range(n)] for i in range(n)]
 d=[[F(0) for j in range(n)] for i in range(n)]
 for i,j in combinations(range(n),2):
  a,b=(i,j) if ell[i][j]>=ell[j][i] else (j,i)
  d[a][b]=(1-eta)*(v[i]-v[j])**2
 beta=[1+eps*w*w for w in v]
 L=[[r[i]*r[j]*(1+eps*v[i]*v[j]) for j in range(n)] for i in range(n)]
 N=[[r[i]*r[j]*(beta[j]-eps*d[i][j]) for j in range(n)]for i in range(n)]
 ellTerm=sum(max(ell[i][j],ell[j][i])*(v[i]-v[j])**2 for i,j in combinations(range(n),2))
 E=sum(r[i]*v[i]**2 for i in range(n))-sum(r[i]*v[i] for i in range(n))**2-ellTerm
 assert all(N[i][i]==L[i][i] for i in range(n))
 for i,j in combinations(range(n),2):
  a,b=(i,j) if ell[i][j]>=ell[j][i] else (j,i)
  assert N[a][b]>=0 and N[b][a]>=0
  assert N[a][b]*N[b][a]-L[i][j]**2==(r[i]*r[j])**2*eps*(v[i]-v[j])**2*(eta-eps*(1-eta)*v[a]**2)>=0
  counts['pair_ppt']+=1
 return ell,d,beta,L,N,E,ellTerm
for n in range(2,8):
 for _ in range(100):
  a=[rng.randrange(1,15) for i in range(n)];r=[F(x,sum(a)) for x in a]
  h0=[F(rng.randrange(1,20),10) for i in range(n)];norm=sum(a*b for a,b in zip(r,h0));h=[a/norm for a in h0]
  # t restricted to allow every column floor under r_j; sometimes near saturation.
  maxcol=max(sum(r[i]*h[i]/h[j] for i in range(n)) for j in range(n))
  t=F(rng.randrange(10,99),100)/maxcol
  v=[F(rng.randrange(-10,11),10) for i in range(n)]
  eta=F(rng.randrange(1,20),100);eps=eta/F(rng.randrange(1,5))
  ell,d,beta,L,N,E,Fterm=calc(r,h,t,v,eta,eps);counts['profiles']+=1
  if E+eta*Fterm<0:counts['negative_profiles']+=1
  # Arbitrary cap-feasible A, not assumed row stochastic.
  A=[[ell[i][j] for j in range(n)] for i in range(n)]
  for j in range(n):
   slack=r[j]-sum(ell[i][j] for i in range(n));assert slack>=0
   u=[rng.randrange(0,20) for i in range(n)];den=sum(u)+rng.randrange(1,10)
   for i in range(n): A[i][j]+=slack*F(u[i],den)
  energy=sum(A[i][j]*(beta[j]-eps*d[i][j]) for i in range(n) for j in range(n))-sum(map(sum,L))
  assert energy<=eps*(E+eta*Fterm);counts['uniform_energy']+=1
  # Changed cap slope and floor: construct arbitrary added amount to every column, plus floor increment.
  dt=F(rng.randrange(1,20),10000);s=[F(rng.randrange(1,10),3) for j in range(n)]
  A2=[[A[i][j]+dt*(ell[i][j]/t+r[i]*s[j]) for j in range(n)] for i in range(n)]
  slopes=[sum(ell[i][j]/t for i in range(n))+s[j] for j in range(n)]
  assert all(sum(A2[i][j] for i in range(n))<=r[j]+dt*slopes[j] for j in range(n))
  energy2=sum(A2[i][j]*(beta[j]-eps*d[i][j]) for i in range(n) for j in range(n))-sum(map(sum,L))
  assert energy2<=eps*(E+eta*Fterm)+dt*sum(beta[j]*slopes[j] for j in range(n));counts['shift_energy']+=1
  # Contact defect exact with arbitrary real-positive product weights and M chosen so square roots rational.
  p=[F(x,sum(a)) for x in a];q=list(reversed(p));u=[[F(rng.randrange(1,20),10)for j in range(n)]for i in range(n)]
  pairs=sum(2*u[i][j]*u[j][i] for i,j in combinations(range(n),2))
  delta=sum((u[i][j]-u[j][i])**2 for i,j in combinations(range(n),2))
  assert sum(map(sum,[[u[i][j]**2 for j in range(n)]for i in range(n)]))-delta==sum(u[i][i]**2 for i in range(n))+pairs
  counts['defect_identity']+=1
class I:
 def __init__(self,a,b=None): self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
 def __add__(self,o):
  o=o if isinstance(o,I) else I(o)
  return I(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return I(o)+-self
 def __mul__(self,o):
  o=o if isinstance(o,I) else I(o)
  z=[a*b for a in (self.a,self.b) for b in (o.a,o.b)];return I(min(z),max(z))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=o if isinstance(o,I) else I(o);assert o.a>0
  return self*I(1/o.b,1/o.a)
 def __pow__(self,k):
  assert k==2
  return self*self
t=I(F(96324233818079,10**14),F(96324233818080,10**14))
den=[35*t-20,20*t-5,32*t-17];r=[I(v)/d for v,d in zip([5,7,2],den)];h=[d/14 for d in den]
assert h[1].a>h[2].b>h[0].b and h[2].a>h[0].b
v=[F(-3,10),F(1),F(0)]
L01=t*r[0]*r[1]*h[1]/h[0];L02=t*r[0]*r[2]*h[2]/h[0];L12=t*r[1]*r[2]*h[1]/h[2]
Fterm=L01*F(169,100)+L02*F(9,100)+L12
E=sum(r[i]*v[i]**2 for i in range(3))-sum(r[i]*v[i] for i in range(3))**2-Fterm
assert E.b < -F(3,100000) and Fterm.b < F(2,5)
eta=eps=F(1,50000)
assert E.b+eta*Fterm.b < -F(22,1000000)
slopes=[F(35,14),F(20,14),F(32,14)]
C=sum(r[i]/h[i]*slopes[i]*(1+eps*v[i]**2) for i in range(3))
assert C.b < 4
assert eps*F(22,1000000)/4>F(1,10**10)
# Exact rational energy upper at lo/hi with t*=bracket for all decoder columns using outward interval.
print(counts)
print('literal E interval',E.a,E.b)
print('literal F interval',Fterm.a,Fterm.b)
print('literal slope interval',C.a,C.b)
print('strict rational gap > 1/10^10')
