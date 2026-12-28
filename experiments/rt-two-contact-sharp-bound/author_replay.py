from fractions import Fraction as F
from random import Random
R=Random(321785)
def tr(A):return [list(x) for x in zip(*A)]
def mm(A,B):
 return [[sum(a*b for a,b in zip(row,col)) for col in tr(B)] for row in A]
def diag(x):
 return [[x[i] if i==j else F(0) for j in range(len(x))] for i in range(len(x))]
def qf(A,v):return sum(v[i]*A[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))
def rank(A):
 C=[list(map(F,row)) for row in A];r=0
 for j in range(len(C[0])):
  p=next((i for i in range(r,len(C)) if C[i][j]),None)
  if p is None:continue
  C[p],C[r]=C[r],C[p]
  z=C[r][j];C[r]=[x/z for x in C[r]]
  for i in range(r+1,len(C)):
   z=C[i][j];C[i]=[x-z*y for x,y in zip(C[i],C[r])]
  r+=1
  if r==len(C):break
 return r
controls=[0]*5
for _ in range(600):
 m=R.randint(1,10);size=[R.randint(1,3) for _ in range(m)]
 n=sum(size);groups=[g for g,v in enumerate(size) for _ in range(v)]
 h=sorted(R.sample(range(1,5*n),n));h=list(map(F,h))
 branch=[R.randint(1,20) for _ in range(n)]
 a=[sum(F(branch[i],h[i]**2) for i in range(n) if groups[i]==g) for g in range(m)]
 b=[sum(F(branch[i],h[i]) for i in range(n) if groups[i]==g) for g in range(m)]
 c=[sum(branch[i] for i in range(n) if groups[i]==g) for g in range(m)]
 P=sorted(R.sample(range(1,5*m),m),reverse=True)
 d=[F(1) if size[g]>1 else F(R.randint(1,7),7) for g in range(m)]
 t=F(R.randint(1,19),20)
 E=[[F(groups[i]==g) for g in range(m)] for i in range(n)]
 HB=[[d[i]*P[i] if i==j else F(P[max(i,j)]) for j in range(m)] for i in range(m)]
 H=mm(mm(E,HB),tr(E))
 D=diag([h[i]/branch[i] for i in range(n)])
 Di=diag([branch[i]/h[i] for i in range(n)])
 L=mm(mm(Di,H),Di)
 assert mm(mm(D,L),D)==H
 controls[0]+=n*n
 S=[[1+F(R.randint(0,10),20) for j in range(n)] for i in range(n)]
 for i in range(n):
  for j in range(i+1,n):
   if groups[i]!=groups[j]:S[i][j]=t*h[j]/h[i]
   S[j][i]=S[i][j]
 K=mm(mm(Di,[[S[i][j]-1 for j in range(n)] for i in range(n)]),Di)
 KB=mm(mm(tr(E),K),E)
 for i in range(m):
  for j in range(i+1,m):
   assert KB[i][j]==t*a[i]*c[j]-b[i]*b[j]
   assert F(c[i],b[i])<F(c[j],b[j])
   controls[1]+=2
 Delta=[[F(i==j)-F(i+1==j) for j in range(m)] for i in range(m)]
 U=[[F(i<=j) for j in range(m)] for i in range(m)]
 G=mm(mm(Delta,HB),tr(Delta))
 RR=mm(mm(tr(U),KB),U)
 for i in range(m):
  for j in range(m):
   v=(d[i]*P[i]-(2-d[i+1])*P[i+1] if i+1<m else d[i]*P[i]) if i==j else (1-d[max(i,j)])*P[max(i,j)] if abs(i-j)==1 else 0
   assert G[i][j]==v
   controls[2]+=1
 for i in range(m-1):
  for v in range(i+1,m):
   assert RR[i][v]-RR[i][v-1]==t*sum(a[:i+1])*c[v]-sum(b[:i+1])*b[v]
   controls[3]+=1
  if i+2<m:assert any(RR[i])
  if i+3<m:
   # Two future linear forms cannot be negatively proportional; determinant nonzero.
   v,w=i+2,i+3
   # For nonzero row forms opposite proportional, both positive sums force common c/b.
   for lam in [F(1,3),F(1),F(7,3)]:
    A=sum(a[:i+2])+lam*sum(a[:i+1]);B=sum(b[:i+2])+lam*sum(b[:i+1])
    assert t*A*c[v]-B*b[v] or t*A*c[w]-B*b[w]
    controls[4]+=1
# Independent PSD tridiagonal algebra controls: positive weighted signless path
# incidence has a prescribed alternating null vector, and rank is block size-1.
count=0
for _ in range(300):
 m=R.randint(2,12);v=[F((-1)**i*R.randint(1,10)) for i in range(m)]
 G=[[F(0) for j in range(m)] for i in range(m)]
 for i in range(m-1):
  u=[F(0)]*m;u[i]=abs(v[i+1]);u[i+1]=abs(v[i])
  w=F(R.randint(1,10),R.randint(1,10))
  for j in [i,i+1]:
   for k in [i,i+1]:G[j][k]+=w*u[j]*u[k]
 assert rank(G)==m-1
 assert all(sum(a*b for a,b in zip(row,v))==0 for row in G)
 for i in range(m-1):
  pre=v[:i+1]+[F(0)]*(m-i-1)
  assert qf(G,pre)==-G[i][i+1]*v[i]*v[i+1]>0
  count+=1
# Exact literal #1437 two-contact witness, rank two and price matrix identity.
X=F(1001,1000);W3=F(1);W2=6*X*X/(3-2*X*X);W1=W2*(6*X*X+3)/4
T=[[W1,W2*X,X*X],[W2*X,W2/2,X],[X*X,X,1]]
beta=2*X+3/X
assert rank(T)==2
assert mm(T,[[2],[-beta],[3]])==[[0],[0],[0]]
H=mm(mm(diag([1,X,X*X]),T),diag([1,X,X*X]))
assert all(H[i][j]==[W1,W2*X*X,X**4][j] for i in range(3) for j in range(i+1,3))
print('PASS',controls,'tridiagonal prefix controls',count,'literal tight rank',rank(T))
