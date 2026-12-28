from fractions import Fraction as F
from itertools import product
from random import Random
X=F(1001,1000);A=F(500,3002001);beta=2*X+3/X
assert A*(2*X*X+4)==X-1
n=[2,1,3];r=[2,1,2];h=[F(1),X,X*X];v=[1,-beta,1]
S=[[1+A*v[i]*v[j]for j in range(3)]for i in range(3)]
M=[[h[j]/h[i]*S[i][j]for j in range(3)]for i in range(3)]
t=(1+A)/X**2;B=[[M[i][j]-t for j in range(3)]for i in range(3)]
C=[[n[i]*(r[i]if i==j else 2)for j in range(3)]for i in range(3)]
cap=[sum(C[i][j]*B[i][j]for i in range(3))for j in range(3)]
assert all(B[i][j]==0 if i>j else B[i][j]>F(1,1000)for i,j in product(range(3),repeat=2))
assert all(0<c<F(1,20)for c in cap)
assert all(x>0 for row in S for x in row)
W2=6*X**2/(3-2*X**2);W1=W2*(6*X**2+3)/4;W=[W1,W2,F(1)]
T=[[W1,W2*X,X**2],[W2*X,W2/2,X],[X**2,X,F(1)]]
assert all(sum(T[i][j]*[2,-beta,3][j] for j in range(3))==0 for i in range(3))
# Independent rational Gram split, equivalent to the square-root factors but avoiding radicals entirely.
u=[F(1),(2+3*X**2/W1)/beta,X**2/W1]
w=[0,3/beta,F(1)]
r1=W1;r2=1-X**4/W1
assert r1>0 and r2>0 and all(x>=0 for x in u+w)
assert all(T[i][j]==r1*u[i]*u[j]+r2*w[i]*w[j]for i,j in product(range(3),repeat=2))
L=[[2*n[i]*n[j]*T[i][j]for j in range(3)]for i in range(3)]
N=[[h[i]/h[j]*L[i][j]for j in range(3)]for i in range(3)]
pi=[n[i]*W[i]for i in range(3)]
for i,j in product(range(3),repeat=2):
 assert N[i][j]<=pi[j]*C[i][j]
 assert (N[i][j]==pi[j]*C[i][j])==(i<=j)
assert sum(L[i][j]for i,j in product(range(3),repeat=2))==t*sum(N[i][j]for i,j in product(range(3),repeat=2))+sum(pi[j]*cap[j]for j in range(3))
# Individual unnormalized kernel contacts attain exact row gate and rank2.
for z,c in [(u,r1),(w,r2)]:
 z=[n[i]*z[i]for i in range(3)]
 assert sum(v[i]*z[i]for i in range(3))==0
 P=sum(z[i]/h[i]for i in range(3));Q=sum(z[i]*h[i]for i in range(3))
 p=[z[i]/h[i]/P for i in range(3)];q=[z[i]*h[i]/Q for i in range(3)]
 reward=sum(z)**2/(P*Q)
 assert sum(M[i][j]*q[i]*p[j]for i,j in product(range(3),repeat=2))==reward
# Rational direct inequalities for the uniform gap.
eps=F(1,10**10)
assert t>F(99,100) and t-eps>F(81,100)
assert A>F(1,10000) and beta<6 and F(9,10)-F(1,1000)>F(7,8)
assert 2*F(1,64)-320000*eps>F(1,40)
assert 120000*eps<F(4,1000)**2
assert 16*F(1,100000)+2*64*320000*eps<F(5,1000)
assert beta-4*X>F(1,2) and F(1,2)*F(1,8)>F(10,1000)
# Additional exact arbitrary product-law controls via integer amplitudes normalized in squared norm.
rng=Random(1229);tests=0
def atom(a,b):
 D=sum(z*z for z in a)*sum(z*z for z in b)
 p=[F(z*z,sum(w*w for w in a)) for z in a];q=[F(z*z,sum(w*w for w in b))for z in b]
 f=F(sum(x*y for x,y in zip(a,b))**2,D)
 alpha=[max(q[i]/C[i][j]for i in range(3))for j in range(3)]
 d=f-sum(cap[j]*p[j]*alpha[j]for j in range(3))
 G=t+sum(B[i][j]*q[i]*p[j]for i,j in product(range(3),repeat=2))-f
 sl=sum(p[j]*B[i][j]*(C[i][j]*alpha[j]-q[i])for i,j in product(range(3),repeat=2))
 assert t-d==G+sl and G>=0 and sl>=0 and t-d>eps
 return f,p,q,alpha,d
for i in range(3000):
 a=[rng.randrange(0,41)for _ in range(3)];b=[rng.randrange(0,41)for _ in range(3)]
 if any(a)and any(b):atom(a,b);tests+=1
# Connected rows and exact dual single-atom averaging.
graphs=0;law_checks=0
for Lsize in range(2,15):
 rows=[(i,Lsize+i,2*Lsize+i)for i in range(Lsize)]+[(i,Lsize+(i+1)%Lsize,2*Lsize+(i+1)%Lsize)for i in range(Lsize)]
 incid={j:[a for a,row in enumerate(rows)if j in row]for j in range(3*Lsize)}
 assert all(len(a)==2 for a in incid.values())
 seen={0}
 while True:
  new=seen|{j for row in rows if seen.intersection(row) for j in row}
  if new==seen:break
  seen=new
 assert len(seen)==3*Lsize;graphs+=1
 for rep in range(12):
  w=[rng.randrange(1,12)for row in rows];mu=[F(v,sum(w))for v in w]
  atoms=[atom([rng.randrange(1,10)for _ in range(3)],[rng.randrange(1,10)for _ in range(3)])for row in rows]
  W=sum(mu[a]*atoms[a][0]for a,row in enumerate(rows))
  penalty=0
  for j,aa in incid.items():
   typ=j//Lsize
   prices=[mu[a]*atoms[a][1][typ]*atoms[a][3][typ]for a in aa]
   penalty+=2*cap[typ]*max(prices)
  assert W-penalty<=sum(mu[a]*atoms[a][-1]for a in range(len(rows)))<t-eps
  law_checks+=1
print('t',t,'caps',cap)
print('product controls',tests,'connected graphs',graphs,'one-atom-per-row laws',law_checks)
