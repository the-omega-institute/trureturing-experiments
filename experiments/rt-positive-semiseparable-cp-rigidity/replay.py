"""Exact semiseparable PSD/CP pivots and five-label endpoint algebra controls."""
from fractions import Fraction as F
from random import Random
rng=Random(29014)
def schur(A,i=0):
 if A[i][i]<=0:raise ValueError('zero pivot')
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
def semimatrix(u,v,d,c):
 return [[d[i]*u[i]*v[i]if i==j else c*u[min(i,j)]*v[max(i,j)] for j in range(len(u))]for i in range(len(u))]
def check(u,v,d,c,A):
 rank=0
 while len(A)>1:
  assert A[0][0]>0 and all(x>=0 for row in A for x in row)
  alpha=c*c*u[0]/(d[0]*v[0]);R=schur(A)
  uu=[u[i]-alpha*v[i]/c for i in range(1,len(A))]
  dd=[(d[i]*u[i]-alpha*v[i])/uu[i-1]for i in range(1,len(A))]
  assert all(x>0 for x in uu)
  assert all(0<=dd[i]<=d[i+1]<=1 for i in range(len(dd)))
  assert R==semimatrix(uu,v[1:],dd,c)
  assert all(x>=0 for row in R for x in row)
  if len(R)>1:assert all(x>0 for x in dd)
  rank+=1;u,v,d,A=uu,v[1:],dd,R
 assert A[0][0]>=0
 return rank+int(A[0][0]>0)
panels=0;accepted=0;steps=0;singular=0;random_psd=0
for it in range(1800):
 n=rng.randrange(2,13);c=F(rng.randrange(11,28),10)
 u=[F(rng.randrange(1,30),rng.randrange(1,8))for _ in range(n)]
 d=[F(rng.randrange(1,11),10)for _ in range(n)]
 if it%3:
  W=[F(1)]*n
  for i in range(n-2,-1,-1):W[i]=W[i+1]*rng.randrange(2000,4001)
 else:W=[F(rng.randrange(1,100),rng.randrange(1,20))for _ in range(n)]
 v=[W[i]*u[i]for i in range(n)];A=semimatrix(u,v,d,c);panels+=1
 if it%5==0 and psd(A):
  # Exact rank n-1 construction: preserve upper moments and first
  # n-1 positive block; set last diagonal to the Schur correction.
  Q=[row[:]for row in A]
  for _ in range(n-1):Q=schur(Q)
  corr=A[-1][-1]-Q[0][0]
  if 0<corr<=u[-1]*v[-1]:
   d[-1]=corr/(u[-1]*v[-1]);A=semimatrix(u,v,d,c)
 if not psd(A):continue
 rr=check(u,v,d,c,A);assert rr in (n,n-1)
 accepted+=1;steps+=n-1;singular+=rr==n-1;random_psd+=it%3==0
print('semiseparable panels',panels,'PSD',accepted,'Schur steps',steps,'rank-minus-one',singular,'non-steep PSD',random_psd)
# Actual zero-boundary reduced moment algebra with asymmetric integer
# branch counts, mixed Schmidt fractions and W ordered steeply.
actual=0;actual_routes=0;actual_pivots=0
for it in range(240):
 m=rng.randrange(3,15);k=rng.randrange(2,12);n=[rng.randrange(1,2*k)for _ in range(m)];q=[min(x,k)for x in n]
 # Choose signed blocks with equal branch/rank so dual diagonals and both
 # AB floors are compatible. Zero sources have arbitrary actual ranks.
 n[1]=n[0];q[1]=q[0];p=F(1,1000*m);t=1-p*p;c=1/t;ep=F(1,100*k*m)
 pi=[F(1),F(1)]+[n[i]*ep**(2*(i-1))/n[0]for i in range(2,m)]
 # Above/below ordering is not needed to check this general mixed rank
 # instance; independent prior zero proof handles both orientations.
 idx=[0]+list(range(2,m));u=[k*n[i]for i in idx];v=[pi[i]for i in idx];d=[F(q[i],k)for i in idx]
 K=semimatrix(u,v,d,c);assert psd(K)
 # strict comparison via normalized offdiag upper bound k*c*ep^distance
 assert 2*k*c*ep/(1-ep)<1
 assert check(u,v,d,c,K)==m-1
 C=[[1+([p,-p]+[F(0)]*(m-2))[i]*([p,-p]+[F(0)]*(m-2))[j]for j in range(m)]for i in range(m)]
 M=[[C[i][i]if i==j else (1/t if i<j and (i,j)!=(0,1)else t)for j in range(m)]for i in range(m)]
 cap=[F(0)]*m;mass=F(0);overlap=F(0)
 for i in range(m):
  for j in range(m):
   a=0 if i<2 else i-1;b=0 if j<2 else j-1;L=K[a][b];N=C[i][j]*L/M[i][j]
   cost=n[i]*q[i]if i==j else k*n[i]
   assert N<=cost*pi[j]
   if M[i][j]>t:assert N==cost*pi[j]
   assert M[i][j]*M[j][i]==C[i][j]**2
   cap[j]+=cost*(M[i][j]-t);mass+=N;overlap+=L;actual_routes+=1
 assert all(0<x<1 for x in cap) and overlap==t*mass+sum(pi[i]*cap[i]for i in range(m))
 actual+=1;actual_pivots+=m-2
print('actual mixed rank zero-boundary rows',actual,'routes',actual_routes,'semiseparable pivots',actual_pivots)
# Five-label endpoint pivot algebra. These are compatible geometric
# price/Gram panels, NOT asserted actual optimizing laws or square kernel.
# Optional14 deliberately shrunk in separate algebra stress (not claimed
# active equality when reduced). Only full-upper c>=d tests product criterion.
five=0;floor_stress=0;half=0;endpoint=0;rejected=0;identity=0
for it in range(3200):
 c0=F(rng.randrange(1,50),100);d0=F(rng.randrange(1,50),100)
 b=c0/(1+c0*c0-c0*d0);a=1/(1/d0+b-c0)
 p=[a,b,c0,d0,c0];sign=[1,-1,1,-1,1];t=(1-c0*d0)**2/(1+c0*c0)
 C=[[1+sign[i]*sign[j]*p[i]*p[j]for j in range(5)]for i in range(5)]
 if min(map(min,C))<t or not 0<t<1:continue
 assert C[0][2]*t==C[0][1]*C[1][2] and C[1][3]*t==C[1][2]*C[2][3] and C[2][4]*t==C[2][3]*C[3][4]
 phi=C[0][3]*C[3][4]-t*C[0][4]
 assert phi==(b-d0)*(a+c0-a*c0*(b+d0))
 assert (phi>=0)==(c0>=d0);identity+=1
 W=[F(1)]*5
 for i in reversed(range(4)):W[i]=W[i+1]*rng.randrange(20,500)
 u=[F(rng.randrange(1,11))for _ in range(5)];v=[W[i]*u[i]for i in range(5)]
 d=[F(rng.randrange(1,11),10)for _ in range(5)];gam=1/t
 X=[[d[i]*u[i]*v[i]if i==j else gam*C[i][j]*u[min(i,j)]*v[max(i,j)]for j in range(5)]for i in range(5)]
 full=it%3!=0
 if not full:X[0][3]=X[3][0]=X[0][3]*F(rng.randrange(0,101),100)
 if not psd(X):rejected+=1;continue
 R=schur(X);assert all(q>=0 for row in R for q in row)
 endpoint+=1;five+=1;floor_stress+=not full
 if full and c0>=d0:
  assert R[0][2]*R[1][3]>=R[0][3]*R[1][2]
  half+=1
print('five-label exact algebra panels',identity,'PSD endpoint checks',endpoint,'upper-bound stress',floor_stress,'full upper c>=d residual products',half,'non-PSD rejected',rejected)
print('PASS')
