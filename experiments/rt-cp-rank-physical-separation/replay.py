"""Exact RT saturated CP-rank separation and minimal physical CP-gap obstructions."""
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
rng=Random(2917)

def outer(u,v):return [[a*b for b in v]for a in u]
def rank(A):
 R=[list(map(F,row))for row in A];m=len(R);n=len(R[0]);i=0
 for j in range(n):
  z=next((k for k in range(i,m)if R[k][j]),None)
  if z is None:continue
  R[i],R[z]=R[z],R[i];d=R[i][j];R[i]=[x/d for x in R[i]]
  for k in range(m):
   if k!=i:
    a=R[k][j];R[k]=[x-a*y for x,y in zip(R[k],R[i])]
  i+=1
  if i==m:break
 return i

# Rational G,K,P, exact Cholesky (LDL) and strict nonsym Schur comparison.
profiles=0;singular=0;schur_checks=0;chol_checks=0;last_strict=0
for g in range(2,17):
 for trial in range(40):
  t=F(rng.randrange(80,100),100)
  # Steep weights, rational square roots of W.
  root=[20**(g-1-i)for i in range(g)];W=[v*v for v in root]
  c=[[F(0)if i==j else F(min(root[i],root[j]),max(root[i],root[j]))/t for j in range(g)]for i in range(g)]
  witness=[rng.randrange(1,6)for i in range(g)]
  d=[sum(c[i][j]*witness[j]/witness[i]for j in range(g))for i in range(g)]
  assert all(0<x<1 for x in d)
  if trial%2:
   d=[x+(1-x)*F(rng.randrange(1,10),10)for x in d]
  else:singular+=1
  G=[[d[i]if i==j else c[i][j]for j in range(g)]for i in range(g)]
  K=[[d[i]if i==j else -c[i][j]for j in range(g)]for i in range(g)]
  P=[[d[i]if i==j else F(1)if i<j else F(W[i],W[j])/t**2 for j in range(g)]for i in range(g)]
  assert all(sum(K[i][j]*witness[j]for j in range(g))>=0 for i in range(g))
  # Exact nonnegative LDL factor, count nonzero columns.
  R=[row[:]for row in G];terms=[];S=F(0)
  for k in range(g):
   for i in range(k,g):
    assert R[i][i]==d[i]-S*F(root[i]**2)/t**2
    for j in range(i+1,g):
     assert R[i][j]==(F(1,root[i])-S*F(root[i],1)/t)*F(root[j],1)/t>0
     chol_checks+=1
   piv=R[k][k]
   if not piv:
    assert k==g-1;break
   assert piv>0
   col=[F(0)]*g;col[k]=1
   for i in range(k+1,g):col[i]=R[i][k]/piv
   assert min(col)>=0;terms.append((piv,col))
   S+=(F(1,root[k])-S*F(root[k],1)/t)**2/piv
   for i in range(k+1,g):
    for j in range(k+1,g):R[i][j]-=piv*col[i]*col[j]
  rec=[[sum(w*z[i]*z[j]for w,z in terms)for j in range(g)]for i in range(g)]
  assert rec==G
  if g>=3:assert len(terms)==g
  else:assert len(terms)==(1 if trial%2==0 else 2)
  # Nonsymmetric P Gaussian pivots vs comparison K Schur.
  A=[row[:]for row in P];C=[row[:]for row in K]
  U=[F(1)]*g;V=[1/(t*t*w)for w in W];pivots=[]
  for k in range(g):
   for i in range(k,g):
    assert A[i][i]>=C[i][i]>=0
    assert U[i]-A[i][i]==1-d[i] and W[i]*V[i]-A[i][i]==1/t**2-d[i]
    for j in range(i+1,g):
     assert A[i][j]==U[i]>=0 and A[j][i]==W[j]*V[i]>0
     assert C[i][j]<0 and A[i][j]*A[j][i]<=C[i][j]**2
     if k>=1:assert A[i][j]*A[j][i]<C[i][j]**2
     schur_checks+=1
   if k==g-1:
    if g>=3:assert A[k][k]>C[k][k]>=0;last_strict+=1
    pivots.append(A[k][k]);break
   assert A[k][k]>=C[k][k]>0
   pivots.append(A[k][k]);cc=V[k]*U[k]/A[k][k]
   for i in range(k+1,g):
    U[i]-=W[i]*cc;V[i]-=cc
   for i in range(k+1,g):
    for j in range(k+1,g):
     A[i][j]-=A[i][k]*A[k][j]/A[k][k]
     C[i][j]-=C[i][k]*C[k][j]/C[k][k]
   if k>=1:
    assert all(A[i][i]>C[i][i]for i in range(k+1,g))
  assert sum(v>0 for v in pivots)==len(terms)
  profiles+=1

# Actual arbitrary-g rational caps and shared-price anchors.
actual=0;route_checks=0;cap_checks=0;hamilton=0
for g in range(3,41):
 eps=F(1,100*(g+100));t=1-eps
 root=[10**(g-1-i)for i in range(g)];W=[v*v for v in root]
 G=[[F(1)if i==j else F(min(root[i],root[j]),max(root[i],root[j]))/t for j in range(g)]for i in range(g)]
 L=[[root[i]*root[j]*G[i][j]for j in range(g)]for i in range(g)]
 M=[[F(1)if i==j else 1/t if i<j else t for j in range(g)]for i in range(g)]
 N=[[L[i][j]/M[i][j]for j in range(g)]for i in range(g)]
 gamma=[sum(M[i][j]-t for i in range(g))for j in range(g)]
 for i in range(g):
  assert sum(G[i][j]for j in range(g)if j!=i)<1
  for j in range(g):
   assert N[i][j]<=W[j]
   if M[i][j]>t:assert N[i][j]==W[j]
   route_checks+=1
 # Hamilton exact invariant box.
 cyc=[(i,(i+1)%g)for i in range(g)];C={tuple(sorted(e))for e in cyc}
 D=[1-sum(G[i][j]for j in range(g)if i!=j and tuple(sorted((i,j))) not in C)for i in range(g)]
 U=[G[i][(i+1)%g]for i in range(g)]
 for i in range(g):
  p=(i-1)%g
  assert U[i]<=D[i]-G[p][i]**2/U[p]<=D[i]-G[p][i]**2/D[p]<=D[i];hamilton+=1
 mass=F(0)
 for i in range(g-1):
  assert W[i]==100*W[i+1]
  gamma[i]+=eps*101;gamma[i+1]+=eps*101
  mass+=101*(W[i]+W[i+1])
 assert all(0<x<1 for x in gamma);cap_checks+=g
 assert sum(map(sum,L))+mass==t*(sum(map(sum,N))+mass)+sum(W[i]*gamma[i]for i in range(g))
 actual+=1

# Product-threshold forbidden graph controls.
patterns={"C4":(4,{(0,1),(1,2),(2,3),(0,3)}),"2K2":(4,{(0,1),(2,3)}),"P4":(4,{(0,1),(1,2),(2,3)}),"C5":(5,{(0,1),(1,2),(2,3),(3,4),(0,4)})}
grid=[F(1,5),F(1,3),F(1,2),F(2,3),F(4,5),F(1)]
us=sorted({a*b for a in grid for b in grid if a*b<1})
threshold_panels=0;compatible={s:0 for s in patterns};own_cap=0
for name,(m,E)in patterns.items():
 for p in product(grid,repeat=m):
  products={(i,j):p[i]*p[j]for i,j in combinations(range(m),2)}
  lo=max(products[e]for e in E);hi=min(v for e,v in products.items()if e not in E)
  for u in us:
   if not lo<=u<=hi:continue
   compatible[name]+=1
   if name!='P4':assert all(x*x==u for x in p)
   else:
    assert p[0]==p[3] and p[1]==p[2] and p[0]*p[1]==u and p[0]>=p[1]
    if p[0]>p[1] and p[0]**2<=1-u:
     t=1-u;c=1-p[1]**2
     assert t+c*c/t<2+2*p[1]**2;own_cap+=1
  threshold_panels+=1
# Denser exact P4 own-cap grid, including very disparate p.
for den in (20,30,50,100):
 for a in range(1,den+1):
  for b in range(1,a):
   H=F(a,den);L=F(b,den);u=H*L;t=1-u
   if H*H<=t:
    c=1-L*L;assert t+c*c/t<2+2*L*L;own_cap+=1

# Uniform indicator kernel obstruction: any signed w with two positives
# and two negatives misses some pair among zero-sum supports of size≤3.
kernel_panels=0
for trial in range(2500):
 m=rng.randrange(4,11);w=[rng.randrange(1,20),rng.randrange(1,20),-rng.randrange(1,20),-rng.randrange(1,20)]+[rng.randrange(-10,11)for _ in range(m-4)]
 rng.shuffle(w)
 T=[S for k in (1,2,3)for S in combinations(range(m),k)if sum(w[i]for i in S)==0]
 cover={e for S in T for e in combinations(S,2)}
 assert len(cover)<m*(m-1)//2;kernel_panels+=1

# Exact finite row-basis verification of rank3 arity bound m≤4.
# Enumerate independent 3 contact columns, use their pivot rows to
# determine each of seven possible nonzero pivot bit patterns.
def cross(u,v):return [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]
def dot(u,v):return sum(a*b for a,b in zip(u,v))
basis_checks=0;full_cover={4:0,5:0,6:0};lift_checks=0
for m in (4,5,6):
 T=[S for k in (1,2,3)for S in combinations(range(m),k)]
 vec=[[int(i in S)for i in range(m)]for S in T];target=set(combinations(range(m),2))
 for ids in combinations(range(len(T)),3):
  A=[[vec[j][i]for j in ids]for i in range(m)]
  pivot=None
  for ijk in combinations(range(m),3):
   X=[A[i]for i in ijk];d=dot(X[0],cross(X[1],X[2]))
   if d:pivot=ijk;break
  if pivot is None:continue
  adjcols=[cross(X[1],X[2]),cross(X[2],X[0]),cross(X[0],X[1])]
  cover=set();valid=[]
  for bits in product((0,1),repeat=3):
   if not any(bits):continue
   coef=[sum(adjcols[j][i]*bits[j]for j in range(3))for i in range(3)]
   z=[dot(row,coef)for row in A]
   if all(x in (0,d)for x in z):
    S=tuple(i for i,x in enumerate(z)if x==d)
    if 1<=len(S)<=3:valid.append(S);cover.update(combinations(S,2))
  basis_checks+=1
  if cover==target:
   full_cover[m]+=1;assert m==4
   # exact singleton-sign kernel relation and principal lift on all types.
   w=[(-1)**i*dot([A[j]for j in range(4)if j!=i][0],cross(*[A[j]for j in range(4)if j!=i][1:]))for i in range(4)]
   assert any(w)and all(sum(w[i]for i in S)==0 for S in valid)
   if sum(x>0 for x in w)!=1:w=[-x for x in w]
   assert sum(x>0 for x in w)==1
   j=next(i for i,x in enumerate(w)if x>0);I=[i for i in range(m)if i!=j]
   coeff=[-F(w[i],w[j])for i in I];assert min(coeff)>=0
   assert all(F(int(j in S))==sum(coeff[z]*int(i in S)for z,i in enumerate(I))for S in valid)
   lift_checks+=1

print('G/K/P profiles',profiles,'singular comparison',singular,'Cholesky entries',chol_checks,'Schur comparisons',schur_checks,'strict final pivots',last_strict)
print('actual arbitrary-g physical networks',actual,'route checks',route_checks,'positive caps',cap_checks,'Hamilton boxes',hamilton)
print('threshold graph panels',threshold_panels,'compatible',compatible,'P4 cap contradictions',own_cap)
print('kernel sign panels',kernel_panels,'rank3 basis checks',basis_checks,'full cover',full_cover,'singleton lifts',lift_checks)
print('PASS')
