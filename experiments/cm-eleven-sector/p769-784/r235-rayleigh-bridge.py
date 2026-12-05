"""Exact diagnostics for the proved row/Rayleigh identity; no Lean claim."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,random
B=Path(__file__).parent
rng=random.Random(235)
def add(z,w):return z[0]+w[0],z[1]+w[1]
def mul(z,w):return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]
def star(z):return z[0],-z[1]
def nsq(z):return z[0]*z[0]+z[1]*z[1]
checks=0
for n in range(1,9):
 for trial in range(128):
  H=[[(F(0),F(0)) for j in range(n)] for i in range(n)]
  w=[[F(0) for j in range(n)] for i in range(n)]
  for i in range(n):
   H[i][i]=(F(rng.randrange(-9,10),7),F(0));w[i][i]=abs(H[i][i][0])
   for j in range(i):
    q=F(rng.randrange(-9,10),11)
    H[i][j]=(3*q,4*q);H[j][i]=star(H[i][j]);w[i][j]=w[j][i]=5*abs(q)
  z=[];u=[]
  for i in range(n):
   q=F(rng.randrange(-7,8),13);z.append((3*q,4*q));u.append(5*abs(q))
  rows=[sum(row,F()) for row in w];a=max(rows)+F(trial%3,17)
  normsq=sum((nsq(v) for v in z),F())
  quadratic=(F(),F());majorant=F()
  for i in range(n):
   for j in range(n):
    assert nsq(H[i][j])==w[i][j]**2
    quadratic=add(quadratic,mul(star(z[i]),mul(H[i][j],z[j])))
    majorant+=w[i][j]*u[i]*u[j]
  slack=sum(((a-rows[i])*u[i]**2 for i in range(n)),F())
  energy=sum((w[i][j]*(u[i]-u[j])**2/2 for i in range(n) for j in range(n)),F())
  assert a*normsq-majorant==slack+energy>=0
  assert quadratic[1]==0 and nsq(quadratic)<=majorant**2
  assert abs(quadratic[0])<=a*normsq
  checks+=1
segments=[(F(0),F(5,12),F(2),F(2,5)),(F(5,12),F(3,4),F(7,4),F(1)),(F(3,4),F(1),F(53,35),F(46,35))]
for lo,hi,a,b in segments:
 assert b*b-4<0
 assert all((a+b*r)**2-4*(1+r*r)>=0 for r in [lo,hi])
assert (F(99,35))**2-8==F(1,1225)
# A non-Hermitian matrix with its first column equal to one has row sum one,
# but sends the unit first vector to a vector of squared norm n>1.
for n in range(2,33):
 A=[[int(j==0) for j in range(n)] for i in range(n)]
 x=[int(j==0) for j in range(n)]
 image=[sum(A[i][j]*x[j] for j in range(n)) for i in range(n)]
 assert all(sum(abs(v) for v in row)==1 for row in A)
 assert sum(v*v for v in x)==1 and sum(v*v for v in image)==n>1
 assert A[0][1]!=A[1][0]
report=dict(status='pass',Hermitian_exact_cases=checks,chord_segments=3,nonHermitian_counterexamples=31,
 identity='a sum_i u_i^2 - sum_ij w_ij u_i u_j = sum_i (a-r_i)u_i^2 + (1/2)sum_ij w_ij(u_i-u_j)^2',
 route='ContinuousLinearMap.norm_eq_iSup_rayleighQuotient for a Hermitian finite matrix',
 general_identity_proof='Expand both squares and swap i,j in one double sum, using w_ij=w_ji; every remaining term is nonnegative.',
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),lean_verification=False)
(B/'r235-rayleigh-bridge.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
