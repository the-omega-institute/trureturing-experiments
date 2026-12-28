"""Exact square Schur pivots and nonuniform signed physical cap obstruction."""
from fractions import Fraction as F
from random import Random
from itertools import product
rng=Random(29108)
sign=[1,-1,1,-1]
pairs=[(0,1),(1,2),(2,3),(0,2),(1,3)]
def gram(columns):
 return [[sum(c[i]*c[j] for c in columns) for j in range(4)] for i in range(4)]
def pivot_tests(X):
 a,b,c,d,e,f=X[0][2],X[1][3],X[0][3],X[1][2],X[0][1],X[2][3]
 return [b*X[0][0]>=e*c,a*X[1][1]>=e*d,b*X[2][2]>=d*f,a*X[3][3]>=c*f]
def rank(X):
 A=[list(map(F,row))for row in X];i=0
 for j in range(len(A[0])):
  k=next((k for k in range(i,len(A))if A[k][j]),None)
  if k is None:continue
  A[i],A[k]=A[k],A[i]; d=A[i][j];A[i]=[a/d for a in A[i]]
  for k in range(i+1,len(A)):
   d=A[k][j]; A[k]=[a-d*b for a,b in zip(A[k],A[i])]
  i+=1
  if i==len(A):break
 return i
# Arbitrary positive integer balance columns and sparse edge mixtures.
square_panels=0;pivot_checks=0;intrinsic=0;no_pivot=0;rank_checks=0
for _ in range(4000):
 cols=[]
 for j in range(rng.randrange(2,9)):
  total=rng.randrange(1,21);x=rng.randrange(total+1);y=rng.randrange(total+1)
  cols.append([F(x),F(y),F(total-x),F(total-y)])
 X=gram(cols)
 if any(X[i][i]==0 for i in range(4)):continue
 assert all(sum(X[i][j]*sign[j]for j in range(4))==0 for i in range(4))
 r=rank(X);assert r<=3
 tests=pivot_tests(X)
 a,b,c,d=X[0][2],X[1][3],X[0][3],X[1][2]
 if a*b>=c*d:assert any(tests);intrinsic+=1
 no_pivot+=not any(tests)
 for i in range(4):
  others=[j for j in range(4)if j!=i]
  R=[[X[j][k]-X[j][i]*X[i][k]/X[i][i]for k in others]for j in others]
  assert all(R[j][j]>=0 for j in range(3))
  assert all(sum(R[j][k]*sign[others[k]]for k in range(3))==0 for j in range(3))
  assert tests[i]==all(x>=0 for row in R for x in row)
  assert rank(R)==r-1
  rank_checks+=1;pivot_checks+=1
 square_panels+=1
# Pure square edge CP gap: four edges, no pair same-sign; rank 3.
gap=gram([[F(1),F(1),F(0),F(0)],[F(0),F(1),F(1),F(0)],[F(0),F(0),F(1),F(1)],[F(1),F(0),F(0),F(1)]])
assert rank(gap)==3 and gap[0][2]==gap[1][3]==0 and not any(pivot_tests(gap))
assert all(gap[i][j]>0 for i,j in [(0,1),(1,2),(2,3),(0,3)])
# Exact scalar cap bound, including k=2 endpoint.
scalar=0
for k in range(2,501):
 top=F((k-1)**2,k*k)*(1+F(2,k))*(1+F(2,k*(k-1)))
 assert 1-top==F((k-2)**2,k**4)>=0
 for n2 in range(1,k):
  for n3 in (1,k-1,rng.randrange(1,k)):
   assert F(n3,k*k)*(1+F(2,k))*(n2+F(2,k))<=top
   scalar+=1
# Parameter replay: literal nonuniform signed geometric means with exact
# triple compatibility, as well as separate floor-route algebra controls.
# Candidate moments are NOT asserted to be physical optima or PSD: test
# precisely the algebra and necessary route-cap/Cauchy subsets used in proof.
params=0;cap_pass=0;cauchy_pass=0;deficient=0;floor=0;unrestricted_fail=0
for it in range(12000):
 k=rng.randrange(1,25)
 n=[rng.randrange(1,2*k+1)for _ in range(4)]
 if k>1 and it%2==0:n[1]=rng.randrange(1,k);n[2]=rng.randrange(1,k)
 d=[F(min(x,k),k)for x in n]
 if it%5:
  # exact rational compatibility p4 and two triple equations
  D=rng.choice((12,16,25,40,50,100,200,500,1000))
  p=[F(rng.randrange(1,10),D)for _ in range(3)]
  if 1/p[0]+p[2]-p[1]<=0:continue
  p.append(1/(1/p[0]+p[2]-p[1]))
  if max(p)>1:continue
  C=[[1+sign[i]*sign[j]*p[i]*p[j]for j in range(4)]for i in range(4)]
  t=C[0][1]*C[1][2]/C[0][2]
  if not F(1,2)<t<1 or C[0][3]<t:continue
  assert t*C[1][3]==C[1][2]*C[2][3]
  assert 1/p[0]+p[2]==1/p[3]+p[1]
 else:
  # independent formal-floor compatible gain panel (not claimed geometric).
  t=F(rng.randrange(5001,9999),10000)
  A=[1+F(rng.randrange(1,10),10000)for _ in range(3)]
  C=[[F(1)for j in range(4)]for i in range(4)]
  for i in range(3):C[i][i+1]=C[i+1][i]=t*A[i]
  C[0][2]=C[2][0]=t*A[0]*A[1];C[1][3]=C[3][1]=t*A[1]*A[2];C[0][3]=C[3][0]=t
  p=[F(1)]*4;floor+=1
 A13=C[0][2]/t;A24=C[1][3]/t;A14=C[0][3]/t;A23=C[1][2]/t
 assert A14>=1 and A23>1
 alpha=C[0][2]*C[1][3]/(C[0][3]*C[1][2])
 assert alpha==A13*A24/(A14*A23) and alpha*alpha<A13*A13*A24*A24
 assert t*t*C[0][3]**2/(C[0][1]*C[2][3]*C[0][2]*C[1][3])==1/(alpha*alpha)
 W=[F(0)]*4;W[3]=1
 # Enforce adjacent Cauchy lower bounds but permit large ratios and use
 # unrelated integer ranks, then test endpoint failure implication.
 for j in (2,1,0):
  W[j]=W[j+1]*max(F(1),t*t/(d[j]*d[j+1]*C[j][j+1]**2),C[j][j+1]**2/t**2)*F(rng.randrange(100,103),100)
 U=[p[i]*n[i]for i in range(4)];V=[U[i]*W[i]for i in range(4)]
 X=[[F(0)for j in range(4)]for i in range(4)]
 for i in range(4):X[i][i]=k*d[i]*U[i]*V[i]
 for i,j in pairs+[(0,3)]:
  X[i][j]=X[j][i]=k*t*U[i]*V[j]/C[i][j]
  if i==0 and j==3 and C[i][j]==t:X[i][j]=X[j][i]=X[i][j]*F(rng.randrange(0,101),100)
 a,b,c,dd,e,f=X[0][2],X[1][3],X[0][3],X[1][2],X[0][1],X[2][3]
 assert a*X[1][1]==d[1]*e*dd and b*X[2][2]==d[2]*dd*f
 tests=pivot_tests(X)
 assert tests[1]==(d[1]==1) and tests[2]==(d[2]==1)
 cap=(k*n[0]*t*(A13*A13-1)<=1 and k*n[1]*t*(A24*A24-1)<=1)
 cap_pass+=cap
 cauchy=(X[0][1]**2<=X[0][0]*X[1][1] and X[2][3]**2<=X[2][2]*X[3][3])
 assert cauchy;cauchy_pass+=1
 if d[1]<1 and d[2]<1:
  deficient+=1
  if not tests[0] and not tests[3]:
   assert d[1]>t*C[0][3]/(C[0][1]*C[1][3])
   assert d[2]>t*C[0][3]/(C[2][3]*C[0][2])
   assert d[1]*d[2]*alpha*alpha>1
   unrestricted_fail+=1
   assert not cap
  if cap:
   assert alpha*alpha<(1+F(2,k*n[0]))*(1+F(2,k*n[1]))
   assert d[1]*d[2]*alpha*alpha<1
   assert tests[0] or tests[3]
 params+=1
# Actual arbitrary nonuniform locked signed rows and partial-price examples.
actual=0;partial=0;route_checks=0;caps=0
for it in range(160):
 if it<120:
  n=[rng.randrange(1,6)for _ in range(4)]
  # choose p4 to enforce signed balance, all positive nonuniform
  p=[F(rng.randrange(1,9),1000)for _ in range(3)]
  p[3:]=[(p[0]*n[0]-p[1]*n[1]+p[2]*n[2])/n[3]]
  if p[3]<=0:continue
  pi=list(map(F,n));z=list(map(F,n));active=set(range(4));actual+=1
 else:
  n=[rng.randrange(1,6)for _ in range(4)]
  p=[F(rng.randrange(1,9),1000)for _ in range(4)]
  p[1]=p[0]*n[0]/n[1]
  pi=[F(n[0]),F(n[1]),F(0),F(0)];z=pi[:];active={0,1};partial+=1
 t=1-2*max(p)**2;C=[[1+sign[i]*sign[j]*p[i]*p[j]for j in range(4)]for i in range(4)]
 M=[row[:]for row in C]
 for i in set(range(4))-active:
  for j in active:M[i][j]=t;M[j][i]=C[i][j]**2/t
 N=[[z[i]*z[j]for j in range(4)]for i in range(4)]
 gamma=[sum(n[i]*(M[i][j]-t)for i in range(4))for j in range(4)]
 assert all(0<g<1 for g in gamma);caps+=4
 assert sum(sign[i]*p[i]*z[i]for i in range(4))==0
 for i in range(4):
  for j in range(4):
   assert M[i][j]>=t and M[i][j]*M[j][i]==C[i][j]**2
   assert N[i][j]<=n[i]*pi[j]
   if M[i][j]>t:assert N[i][j]==n[i]*pi[j]
   route_checks+=1
 assert sum(M[i][j]*N[i][j]for i in range(4)for j in range(4))==sum(map(sum,N))
 assert sum(map(sum,N))==t*sum(map(sum,N))+sum(pi[j]*gamma[j]for j in range(4))
 assert rank(N)==1
print('square kernels',square_panels,'pivot equivalences',pivot_checks,'rank checks',rank_checks,'intrinsic sufficient',intrinsic,'no pivot',no_pivot,'bare square cp-gap rank3')
print('integer scalar cap controls',scalar,'parameter panels',params,'separate formal floors',floor,'cap pass',cap_pass,'pair Cauchy pass',cauchy_pass,'both deficient',deficient,'uncapped endpoint failures',unrestricted_fail)
print('actual full nonuniform locks',actual,'partial supports',partial,'routes',route_checks,'caps',caps)
# Six-label compatibility: enumerate rational starting triples and derive
# all remaining magnitudes from the mandatory consecutive-triple equations.
# Only actual positive admissible alternating sign geometric means are counted;
# longer-pair contact compatibility checked exactly, not assumed.
six_panels=0;six_compatible=0;uniform_six=0;case_counts=[0]*4
P=sorted({F(a,b)for b in range(2,14)for a in range(1,b)})
for a,b,c in product(P[::2],repeat=3):
 x=1/a+c-b
 if x<=0:continue
 d=1/x;x=1/b+d-c
 if x<=0:continue
 e=1/x;x=1/c+e-d
 if x<=0:continue
 f=1/x;v=[a,b,c,d,e,f]
 if any(v[i]*v[j]>=1 for i in range(6)for j in range(i+1,6)if (i-j)%2):continue
 t=(1-a*b)*(1-b*c)/(1+a*c)
 assert t==(1-b*c)*(1-c*d)/(1+b*d)==(1-c*d)*(1-d*e)/(1+c*e)==(1-d*e)*(1-e*f)/(1+d*f)
 six_panels+=1
 left=[t*(1+a*e)==(1-a*b)*(1-b*e),t*(1+a*e)==(1-a*d)*(1-d*e)]
 right=[t*(1+b*f)==(1-b*c)*(1-c*f),t*(1+b*f)==(1-b*e)*(1-e*f)]
 assert left==[e==c,a==c] and right==[f==d,b==d]
 if any(left) and any(right):
  six_compatible+=1
  for i,j in product(range(2),repeat=2):
   if left[i] and right[j]:case_counts[2*i+j]+=1
  assert len(set(v))==1;uniform_six+=1
# Last branch algebra without physical feasibility: if c != d and middle
# compatibility held, be=2/(cd)-1>1 conflicts with opposite sign.
corner=0
for c,d in product(P,repeat=2):
 if c==d or c*d>=1:continue
 b=1/c+c-1/d;e=1/d+d-1/c
 assert e-b==(c-d)*(2/(c*d)-1)
 if b>0 and e>0 and 1/b+d==1/e+c:assert b*e==2/(c*d)-1>1
 corner+=1
print('six-label consecutive compatibility',six_panels,'long-pair compatible',six_compatible,'uniform',uniform_six,'branch counts',case_counts,'corner identities',corner)
print('PASS')
