from itertools import product,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
from random import Random
from math import prod
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
TR=((0,1,5),(0,2,4),(1,2,3),(3,4,5))
R=Random(291522)
def det(A):
 n=len(A)
 return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*prod(A[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def monomial(w,c,ids):
 ans=defaultdict(F)
 for sign in product((-1,1),repeat=len(ids)):
  z=0;coef=F(1)
  for i,j in zip(ids,sign):
   z+=w[i]*j;coef*=c[i] if j==1 else 1/(4*c[i])
  ans[z]+=coef
 return ans
def detpoly(w,c):
 terms=[(1,())]+[(-1,(i,i)) for i in range(6)]+[(-2,x) for x in TR]+[(1,(i,i,i+3,i+3)) for i in range(3)]+[(-2,(i,i+3,j,j+3)) for i in range(3) for j in range(i+1,3)]
 ans=defaultdict(F)
 for a,ids in terms:
  for e,v in monomial(w,c,ids).items(): ans[e]+=a*v
 return {e:v for e,v in ans.items() if v}
def lead(w,c):
 D=detpoly(w,c)
 return (D[max(D)]>0)
def normal_triangle(w,c,J,I):
 V=sorted({v for j in J for v in E[j]});v3=next(v for v in range(4) if v not in V);perm=V+[v3]
 new=[E.index(tuple(sorted((perm[a],perm[b])))) for a,b in E]
 C=[c[k] for k in new]
 stars=[C[k] if new[k]%3 in I else F(0) for k in (2,4,3)]
 A=[[F(i==j==3) for j in range(4)] for i in range(4)]
 for k,(i,j) in enumerate(E):A[i][j]=A[j][i]=-C[k] if k in (0,1,5) else -stars[i]
 return A
def predicted(w,c):
 S=[w[i]+w[i+3] for i in range(3)];M=max(S);I={i for i in range(3) if S[i]==M}
 Ts=[sum(w[j] for j in a) for a in TR];T=max(Ts);J=TR[Ts.index(T)];m=len(I);sg=(T>2*M)-(T<2*M)
 P=[c[i]*c[i+3] for i in range(3)]
 if sg==1:return False,(m,sg)
 if sg==-1:
  if m==1:return True,(m,sg)
  if m==2:return len({P[i] for i in I})>1,(m,sg)
  K=sum(x*x for x in P)-2*sum(P[i]*P[j] for i in range(3) for j in range(i+1,3))
  return K>0,(m,sg)
 H=normal_triangle(w,c,J,I)
 return det(H)>0,(m,sg)
counts=Counter()
for _ in range(14000):
 w=[R.randrange(1,8) for i in range(6)]
 c=[F(R.randrange(1,11),R.randrange(1,11)) for i in range(6)]
 want,reg=predicted(w,c);assert lead(w,c)==want,(w,c,reg)
 counts[reg]+=1
print('arbitrary rational offsets, exact sign',sum(counts.values()),dict(sorted(counts.items())))

# Generate singular equality-star mixed normalized limits; physical face 012.
def mat3_boundary(a,b,d,y):
 H=[[F(i==j==3) for j in range(4)] for i in range(4)]
 for (i,j,c) in [(0,1,b),(0,2,a),(1,2,d),(0,3,y[0]),(1,3,y[1]),(2,3,y[2])]:H[i][j]=H[j][i]=-c
 return H
def check_singular(u,stars,a,b,d,y,coeffs,k):
 w=[u[0]+u[1],u[0]+u[2],stars[0],stars[2],stars[1],u[1]+u[2]]
 c=[b,a,coeffs[0],coeffs[2],coeffs[1],d]
 H=mat3_boundary(a,b,d,y)
 assert det(H)==0 and all(sum(H[i][j]*k[j] for j in range(4))==0 for i in range(4))
 assert all(k[i]!=0 for i in range(4))
 for i in range(3):
  if stars[i]==u[i]:
   assert y[i]==coeffs[i]>0
   assert k[i]**2-k[i]*k[3]/(2*y[i])>0
  else:
   assert y[i]==0 and k[i]*k[3]<0
 assert not lead(w,c)
 return w,c
def rr():return F(R.randrange(1,10),R.randrange(1,10))
for _ in range(350):
 u=[R.randrange(2,9) for i in range(3)]
 y2=rr();a,d=rr(),rr();b=2*a*d/y2**2
 y=[F(0),F(0),y2];v=[rr(),rr(),y2];p=[R.randrange(1,u[0]),R.randrange(1,u[1]),u[2]]
 k=[-d/b,-a/b,F(1),y2]
 check_singular(u,p,a,b,d,y,v,k)
for _ in range(350):
 u=[R.randrange(2,9) for i in range(3)]
 a,d=rr(),rr();y0,y1=rr(),rr()
 while y0*d==y1*a:y0+=1
 h=y0*d-y1*a;b=h*h/(2*a*d)
 y=[y0,y1,F(0)];v=[y0,y1,rr()];p=[u[0],u[1],R.randrange(1,u[2])]
 k=[F(1),-a/d,-h*(y0*d+y1*a)/(2*a*d*d),h/d]
 check_singular(u,p,a,b,d,y,v,k)
# Degenerate hyperbolic triangle in the normalized Schur matrix.
def cosh(q):return (q+1/q)/2
def sinh(q):return (q-1/q)/2
for _ in range(350):
 u=[R.randrange(2,9) for i in range(3)];y=[rr(),rr(),rr()]
 q=1+rr();r=1+rr()
 # vertices0,1,2 are ordered on a geodesic
 b=(cosh(q)-1)*y[0]*y[1];d=(cosh(r)-1)*y[1]*y[2];a=(cosh(q*r)-1)*y[0]*y[2]
 K=[sinh(r)/sinh(q*r),F(-1),sinh(q)/sinh(q*r)]
 k=[K[i]/y[i] for i in range(3)]+[sum(K)]
 assert 0<K[0]+K[2]<1
 check_singular(u,u,a,b,d,y,y,k)
# All ideal additive rate singular limiting Gram.
for _ in range(350):
 lam=[R.randrange(1,9) for i in range(4)]
 w=[lam[a]+lam[b] for a,b in E]
 c=[rr(),rr(),rr(),F(0),F(0),F(0)]
 x,y=rr(),rr();P=[(x+y)**2,x*x,y*y]
 for i in range(3):c[i+3]=P[i]/c[i]
 H=[[F(0) if i==j else -c[E.index(tuple(sorted((i,j))))] for j in range(4)] for i in range(4)]
 assert det(H)==0 and not lead(w,c)
print('singular affine boundary exact sign: 350 each m1/m2/m3 mixed and 350 all-ideal')

def polynomial(w,c,terms):
 d=defaultdict(F)
 for a,inds in terms:
  for e,v in monomial(w,c,inds).items():d[e]+=a*v
 return {e:v for e,v in d.items() if v}
def rawlimit(w,c,k):
 u,v=E[k];a,b=[j for j in range(4) if j not in (u,v)];perm=[u,v,a,b]
 perm=[E.index(tuple(sorted((perm[i],perm[j])))) for i,j in E]
 r,a,b,o,c1,d=perm
 N=polynomial(w,c,[(1,(a,b)),(1,(c1,d)),(1,(r,a,c1)),(1,(r,b,d)),(-1,(r,r,o)),(1,(o,))])
 P=polynomial(w,c,[(1,(r,r)),(1,(a,a)),(1,(d,d)),(2,(r,a,d)),(-1,())])
 Q=polynomial(w,c,[(1,(r,r)),(1,(b,b)),(1,(c1,c1)),(2,(r,b,c1)),(-1,())])
 if not N:return F(0)
 n,p,q=max(N),max(P),max(Q)
 if 2*n<p+q:return F(0)
 sign=1 if N[n]>0 else -1
 if 2*n>p+q:return F(sign)
 return sign*min(F(1),N[n]**2/(P[p]*Q[q]))
def cofac(A,i,j):
 return (-1)**(i+j)*det([[A[k][l] for l in range(4) if l!=j] for k in range(4) if k!=i])
def normlimit(A,edge):
 i,j=[a for a in range(4) if a not in E[edge]]
 x=cofac(A,j,i);d=cofac(A,i,i)*cofac(A,j,j)
 assert d>0
 return (1 if x>0 else -1 if x<0 else 0)*min(F(1),x*x/d)
Nchecks=0
for _ in range(6000):
 w=[R.randrange(1,6) for j in range(6)]
 c=[rr() for j in range(6)]
 S=[w[i]+w[i+3] for i in range(3)];M=max(S);I={i for i in range(3) if S[i]==M};Ts=[sum(w[j] for j in a) for a in TR];T=max(Ts)
 if T==2*M:
  J=TR[Ts.index(T)];V=sorted({v for j in J for v in E[j]});v3=next(v for v in range(4) if v not in V)
  perm=V+[v3];new=[E.index(tuple(sorted((perm[a],perm[b])))) for a,b in E];H=normal_triangle(w,c,J,I)
  for k in range(6):assert normlimit(H,k)==rawlimit(w,c,new[k]);Nchecks+=1
 elif T<2*M and len(I)==3:
  H=[[F(0) if i==j else -c[E.index(tuple(sorted((i,j))))] for j in range(4)] for i in range(4)]
  for k in range(6):assert normlimit(H,k)==rawlimit(w,c,k);Nchecks+=1
print('normalized cofactor angle limit checks',Nchecks)

# Exact actual 18-cell phase diagram; row and pairing are independently verified in #4099.
pairs=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),(1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[(a,3,4,b,8,9) for a,b in pairs];w=[3,3,3,7,5,6,4,5,1,3]
Scheck=0
for v in [F(i,4) for i in range(1,41)]:
 c=[F(1,2)]*10;c[5]=v/2
 flat=0;rho=min(F(1),v/4);opp=1-2*rho
 for row in rows:
  ww=[w[j] for j in row];cc=[c[j] for j in row];d=lead(ww,cc)
  if d:flat+=1
  assert d==(row[3]==5 and v>4)
  if row[3]==5:
   want=[(1 if opp>=0 else -1)*opp**2,rho,rho,-rho,F(1),F(1)]
   assert [rawlimit(ww,cc,k) for k in range(6)]==want
  Scheck+=1
 assert flat==(6 if v>4 else 0)
print('literal global offset phase',Scheck,'40 intercept factors, exact threshold 4 inclusive')
