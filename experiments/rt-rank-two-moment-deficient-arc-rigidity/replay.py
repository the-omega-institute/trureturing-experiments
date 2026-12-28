"""Exact rank-two moment, deficient arc, Choi and non-gauge contact controls."""
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
rng=Random(2913)

def outer(u,v):return [[a*b for b in v]for a in u]
def add(A,B):return [[a+b for a,b in zip(x,y)]for x,y in zip(A,B)]
def bal(M,N):
 m=len(M);return [sum(M[i][j]*N[i][j]-M[j][i]*N[j][i]for j in range(m))for i in range(m)]
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def rank2_parts(e0,e1,A,B,a,b):
 den=1-a*b;assert den>0
 u=[x+a*y for x,y in zip(e0,e1)];w=[b*x+y for x,y in zip(e0,e1)]
 v=[(x-b*y)/den for x,y in zip(A,B)];z=[(y-a*x)/den for x,y in zip(A,B)]
 assert min(u+w+v+z)>=0
 return u,v,w,z

# Universal integer cap inequality and weighted potential.
integer_checks=0;potential_checks=0
for k in range(2,101):
 for q in range(1,k+1):
  for r in range(1,k+1):
   if q==r==k:continue
   R=(1+F(2,q*q))*(1+F(2,r*r));K=(R+1)**2/(4*R)
   assert F(q*r,k*k)*K<1;integer_checks+=1
 for n in range(1,k):
  if k>=3:
   assert (F(n)+F(2,n))/k<=1;potential_checks+=1
# Kantorovich exact weighted ratio check and triangle lower.
for _ in range(3000):
 a=F(rng.randrange(1,20),rng.randrange(1,20));b=a+F(rng.randrange(1,20),rng.randrange(1,20))
 w=[rng.randrange(1,30)for i in range(6)]
 r=[a+(b-a)*F(rng.randrange(101),100)for i in w]
 U=F(sum(x*y for x,y in zip(w,r)),sum(w));V=F(sum(x/y for x,y in zip(w,r)),sum(w))
 assert U*V<=(a+b)**2/(4*a*b)
for a,b,c in product([F(0),F(1)],repeat=3):assert F(9,8)+a*b*c-(a+b+c)/2>=F(1,8)

# Exact balanced rank-two algebra panels.  Build positive M solving the
# individual linear balance constraints for two perturbed rank-one factors.
# These algebraic panels are NOT sampled feasible physical gates.
def corrections(C):
 m=len(C);n=len(C[0]);R=[list(map(F,row))+[-sum(row)]for row in C]
 piv=[];i=0
 for j in range(n):
  a=next((h for h in range(i,m)if R[h][j]),None)
  if a is None:continue
  R[i],R[a]=R[a],R[i];x=R[i][j];R[i]=[v/x for v in R[i]]
  for h in range(m):
   if h!=i:
    z=R[h][j];R[h]=[u-z*v for u,v in zip(R[h],R[i])]
  piv.append(j);i+=1
  if i==m:break
 assert all(not R[h][-1]for h in range(i,m))
 y=[F(0)]*n
 for h,j in enumerate(piv):y[j]=R[h][-1]
 return y

balanced_panels=0;generic=0;rectangle_checks=0
for trial in range(700):
 m=rng.randrange(3,8)
 e0=[F(1),F(0)]+[F(rng.randrange(1,9),5)for _ in range(m-2)]
 e1=[F(0),F(1)]+[F(rng.randrange(1,9),5)for _ in range(m-2)]
 a=F(rng.randrange(1,5),10);b=F(rng.randrange(1,5),10)
 u=[x+a*y for x,y in zip(e0,e1)];w=[b*x+y for x,y in zip(e0,e1)]
 v=[x*(1+F(rng.randrange(-2,3),10000))for x in u]
 z=[x*(1+F(rng.randrange(-2,3),10000))for x in w]
 A=[x+b*y for x,y in zip(v,z)];B=[a*x+y for x,y in zip(v,z)]
 N=add(outer(u,v),outer(w,z))
 assert N==add(outer(e0,A),outer(e1,B))
 am=min(B[i]/A[i]for i in range(m)if A[i]);bm=min(A[i]/B[i]for i in range(m)if B[i])
 assert a<=am and b<=bm and am*bm<1
 edges=[(i,j)for i in range(m)for j in range(m)if i!=j]
 C=[]
 for U,V in [(u,v),(w,z)]:
  for i in range(m-1):
   C.append([(U[p]*V[q])*(int(p==i)-int(q==i))for p,q in edges])
 delta=corrections(C);M=[[F(1)]*m for _ in range(m)]
 for (i,j),x in zip(edges,delta):M[i][j]+=x
 if min(min(row)for row in M)<=0:continue
 assert all(x==0 for x in bal(M,outer(u,v))+bal(M,outer(w,z))+bal(M,N))
 D00=bal(M,outer(e0,A));D10=bal(M,outer(e1,A));D01=bal(M,outer(e0,B));D11=bal(M,outer(e1,B))
 assert all(x+y==0 for x,y in zip(D00,D11))
 x=a/(1+a*b);y=b/(1+a*b)
 assert all(p+x*q-y*r==0 for p,q,r in zip(D00,D10,D01))
 for i,j in combinations(range(m),2):
  det=-D10[i]*D01[j]+D10[j]*D01[i]
  if det:
   xx=(D00[i]*D01[j]-D00[j]*D01[i])/det
   yy=(-D10[i]*D00[j]+D10[j]*D00[i])/det
   assert (xx,yy)==(x,y);generic+=1;break
 assert x*y==a*b/(1+a*b)**2 and a*b<1
 for f,g in [(F(0),F(0)),(am,bm),(am/2,bm/3),(a,b)]:
  u1,v1,u2,v2=rank2_parts(e0,e1,A,B,f,g)
  assert add(outer(u1,v1),outer(u2,v2))==N
  L=bal(M,outer(u1,v1))
  assert all(L[i]*(1-f*g)==(1+f*g)*D00[i]+f*D10[i]-g*D01[i]for i in range(m))
  rectangle_checks+=1
 balanced_panels+=1

# Choi floor orientations: exact gauge feasibility; pure cyclic or ordered.
orientation_cases=0;ordered=0;cyclic=0;price_controls=0
for r in (F(99,100),F(999,1000),F(9999,10000),F(199,200)):
 D=r*r-r+1;b=1/D;c=r*r/D
 M0=[[1+(1-r)**2/D if i==j else b if (j-i)%3==1 else c for j in range(3)]for i in range(3)]
 Pairs=list(combinations(range(3),2))
 for mask in range(8):
  arcs=[(j,i)if mask>>z&1 else (i,j)for z,(i,j)in enumerate(Pairs)]
  floor=[(j,i)for i,j in arcs];valid=[]
  for t in [c,b,c*c/b,b*b/c]:
   if t>c:continue
   h=[F(1),None,None]
   for _ in range(3):
    for i,j in floor:
     if h[i] is not None and h[j] is None:h[j]=h[i]*t/M0[i][j]
     elif h[j] is not None and h[i] is None:h[i]=h[j]*M0[i][j]/t
   M=[[M0[i][j]*h[j]/h[i]for j in range(3)]for i in range(3)]
   if all(M[i][j]==t for i,j in floor)and all(M[i][j]>t for i,j in arcs):
    valid.append(t)
    if t==c:cyclic+=1
    else:ordered+=1
  assert len(valid)<=1;orientation_cases+=1
 for _ in range(150):
  u=F(rng.randrange(1,20),rng.randrange(1,20));s=F(rng.randrange(1,20),rng.randrange(1,20));d=F(rng.randrange(1,10),10)
  assert r*r*(u+s)/d>r*r*u+r**3*s
  assert d*(u+r*s)<u+s
  assert r**4*u*d<r**4*u+r**3*s
  ss=[F(rng.randrange(0,9),3)for i in range(3)]
  diag=[u+ss[i]+ss[(i-1)%3]for i in range(3)];forward=[u+r*ss[i]for i in range(3)]
  assert all(a>=b for a,b in zip(diag,forward))
  assert any(a>b for a,b in zip(diag,forward))==any(ss)
  price_controls+=4
assert cyclic==4 and ordered==12

# Actual non-symmetrizable 4-label row with exact two contacts and continuum
# of rank-two stationary factorizations along one balance line.
r=F(999,1000);D=r*r-r+1;t=r*r/D;b=1/D;a0=(1-r)**2/D
M=[[F(1)if i==j else 1/t if i==0 else t if j==0 else b if (j-i)%3==1 else t for j in range(4)]for i in range(4)]
for i in range(1,4):M[i][i]=1+a0
p=[F(4),F(1),F(1),F(1)]
N=[[F(4)if i==j==0 else 1/t**2 if j==0 else F(1)for j in range(4)]for i in range(4)]
L=[[F(4)if i==j==0 else 1/t if i==0 or j==0 else F(1)for j in range(4)]for i in range(4)]
assert b/t>1 and (b/t)**3!=1
assert all(N[i][j]<=p[j] and (M[i][j]==t or N[i][j]==p[j])for i in range(4)for j in range(4))
assert sum(M[i][j]*N[i][j]for i in range(4)for j in range(4))==sum(map(sum,L))
gamma=[sum(M[i][j]-t for i in range(4))for j in range(4)]
# Three anchor pair rows, full branches (4,1), price ray 4:1.
for j in range(1,4):gamma[0]+=5*(1-t);gamma[j]+=5*(1-t)
assert all(0<g<1 for g in gamma)
anchor_mass=3*25
assert sum(map(sum,L))+anchor_mass==t*(sum(map(sum,N))+anchor_mass)+dot(p,gamma)
# Exact rank2 rectangle: every point on balance line gives true contacts.
e0=[F(1),F(0),F(0),F(0)];e1=[F(0),F(1),F(1),F(1)]
A=[F(4),F(1),F(1),F(1)];B=[1/t**2,F(1),F(1),F(1)]
assert N==add(outer(e0,A),outer(e1,B))
D00=bal(M,outer(e0,A));D10=bal(M,outer(e1,A));D01=bal(M,outer(e0,B))
assert any(D00)and D01==D00 and D10==[-4*t*t*x for x in D00]
gauge=[F(1),1/t,1/t,1/t];true_factors=0
for q in range(101):
 aa=F(q,100)/(4*t*t);bb=(1-4*t*t*aa)/(1-aa)
 U,V,W,Z=rank2_parts(e0,e1,A,B,aa,bb)
 assert add(outer(U,V),outer(W,Z))==N
 for U0,V0 in [(U,V),(W,Z)]:
  X=outer(U0,V0);assert all(v==0 for v in bal(M,X))
  Y=[[X[i][j]*gauge[j]/gauge[i]for j in range(4)]for i in range(4)]
  assert all(Y[i][j]**2==Y[i][i]*Y[j][j] and Y[i][j]==Y[j][i]for i in range(4)for j in range(4))
  assert sum(M[i][j]*X[i][j]for i in range(4)for j in range(4))==sum(map(sum,Y))
  true_factors+=1
# Distinct support example: s singleton and cyclic core alone are both true,
# cross energy bound holds for actual M, fails if all their cross floor.
UA=[F(1),F(0),F(0),F(0)];VA=UA.copy();UB=[F(0),F(1),F(1),F(1)];VB=UB.copy()
Eab=sum(M[i][j]*UA[i]*VB[j]for i in range(4)for j in range(4));Eba=sum(M[i][j]*UB[i]*VA[j]for i in range(4)for j in range(4))
assert Eab*Eba==9 and t*t*9<9
print('integer caps',integer_checks,'deficient potential',potential_checks,'Kantorovich',3000,'triangle corners',8)
print('balanced rank2 algebra panels',balanced_panels,'generic unique candidates',generic,'rectangle identities',rectangle_checks)
print('Choi orientation cases',orientation_cases,'cyclic valid',cyclic,'ordered valid',ordered,'price controls',price_controls)
print('actual non-gauge rank2 exact2: 4 sources,3 anchors, max cap',max(gamma),'true rank2 factor checks',true_factors)
# Choi Cauchy--Binet minor products: rank equals min(types,3).
def det3(A):
 return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])
minor_checks=0
for r in [F(99,100),F(999,1000),F(1,2),F(7,9),F(4,5)]:
 D=r*r-r+1
 U=[[F(1),F(0),1/r,F(1)],[1/r,F(1),F(0),F(1)],[F(0),1/r,F(1),F(1)]]
 V=[[F(1),F(0),r,F(1)],[r,F(1),F(0),F(1)],[F(0),r,F(1),F(1)]]
 for S in combinations(range(4),3):
  value=det3([[row[j]for j in S]for row in U])*det3([[row[j]for j in S]for row in V])
  expected=(r+1)**2*D**2/r**3 if S==(0,1,2) else D**2/r**2
  assert value==expected>0;minor_checks+=1
# Balanced rank2 price-compatible candidate on known optimal 2label row,
# fails even universal Cauchy scalar upper (not a true moment).
t=F(9,10);M=[[2-t,t],[t,2-t]];N=[[F(1),F(1,2)],[F(1,2),F(1)]]
assert all(x==0 for x in bal(M,N))
assert N[0][0]*N[1][1]-N[0][1]*N[1][0]>0 and all(x<=1 for row in N for x in row)
upper=2+2*F(1,2)
assert sum(M[i][j]*N[i][j]for i in range(2)for j in range(2))==upper+1-t
assert sum(map(sum,M))==4
print('Choi rank minor products',minor_checks,'balanced candidate strict scalar gap',1-t)
print('PASS')
