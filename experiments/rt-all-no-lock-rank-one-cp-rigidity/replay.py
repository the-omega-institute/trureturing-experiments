"""Exact second Schur pivot ratio controls and square-kernel residual replay."""
from fractions import Fraction as F
from random import Random
rng=Random(29015)
def schur(A,i=0):
 assert A[i][i]>0
 J=[j for j in range(len(A))if j!=i]
 return [[A[j][k]-A[j][i]*A[i][k]/A[i][i]for k in J]for j in J]
def psd(A):
 A=[r[:]for r in A]
 while A:
  if any(A[i][i]<0 for i in range(len(A))):return False
  j=next((i for i in range(len(A))if A[i][i]>0),None)
  if j is None:return not any(v for row in A for v in row)
  A=schur(A,j)
 return True
# Literal geometry and active upper formula; no assertion these arbitrary
# parameter matrices are complete optimizing laws or have signed kernel.
# Optional extreme pair stress reduces upper within its cap bound.
geom=0;PSD=0;optional=0;c_small=0;ratios=0;second=0
for it in range(5000):
 c=F(rng.randrange(1,50),100);d=F(rng.randrange(1,50),100)
 b=c/(1+c*c-c*d);a=1/(1/d+b-c);p=[a,b,c,d,c];sign=[1,-1,1,-1,1]
 t=(1-c*d)**2/(1+c*c);C=[[1+sign[i]*sign[j]*p[i]*p[j]for j in range(5)]for i in range(5)]
 if not 0<t<1 or min(map(min,C))<t:continue
 assert t*C[0][2]==C[0][1]*C[1][2] and t*C[1][3]==C[1][2]*C[2][3] and t*C[2][4]==C[2][3]*C[3][4]
 assert C[0][2]==C[0][4] and C[1][2]==C[1][4]
 geom+=1;W=[F(1)]*5
 for i in reversed(range(4)):W[i]=W[i+1]*rng.randrange(20,500)
 U=[F(rng.randrange(1,11))for _ in range(5)];V=[U[i]*W[i]for i in range(5)];rankd=[F(rng.randrange(1,11),10)for _ in range(5)]
 X=[[rankd[i]*U[i]*V[i]if i==j else C[i][j]*U[min(i,j)]*V[max(i,j)]/t for j in range(5)]for i in range(5)]
 reduced=it%3==0
 if reduced:X[0][3]=X[3][0]=X[0][3]*F(rng.randrange(0,101),100)
 eta=V[4]/V[2];assert X[0][4]==eta*X[0][2] and X[1][4]==eta*X[1][2]
 ratios+=1
 if not psd(X):continue
 R=schur(X);assert all(v>=0 for row in R for v in row)
 assert R[0][3]==eta*R[0][1]
 assert R[1][3]/eta==R[1][1]+(C[2][4]/t-rankd[2])*U[2]*V[2]>R[1][1]
 assert R[1][3]*R[0][0]>=R[0][1]*R[0][3]
 PSD+=1;optional+=reduced;c_small+=c<d;second+=1
print('five-geometry panels',geom,'exact proportional identities',ratios,'PSD endpoint+second tests',second,'upper-bound stress',optional,'previous c<d',c_small)
# Separate synthetic square-kernel residual controls: ratio identities with
# actual signed kernel, but no claim these are physical incidence moments.
s=[-1,1,-1,1];panels=0;positive=0
for _ in range(2000):
 eta=F(rng.randrange(1,20),rng.randrange(1,20));N=rng.randrange(2,9)
 row3=[F(rng.randrange(1,15))for i in range(N)]
 row2=[eta*0+F(rng.randrange(0,1+int((1+eta)*row3[i])))for i in range(N)]
 extra=[F(rng.randrange(0,9))if row2[i]==0 else F(0)for i in range(N)]
 if not any(row2):continue
 row5=[eta*a+b for a,b in zip(row3,extra)]
 row4=[a+b-c for a,b,c in zip(row3,row5,row2)]
 assert all(x>=0 for x in row4)
 V=[row2,row3,row4,row5];R=[[sum(a*b for a,b in zip(x,y))for y in V]for x in V]
 assert all(sum(R[i][j]*s[j]for j in range(4))==0 for i in range(4))
 assert R[0][3]==eta*R[0][1] and R[1][3]>=eta*R[1][1]
 assert R[1][3]*R[0][0]>=R[0][1]*R[0][3]
 Q=schur(R);assert all(a>=0 for row in Q for a in row)
 panels+=1;positive+=R[1][3]>eta*R[1][1]
print('synthetic square kernel full second nonnegative pivots',panels,'strict ratio',positive)
print('PASS')
