from itertools import product,permutations
from random import Random
from fractions import Fraction as Q
from math import prod
R=Random(291290)
def det(A):
 n=len(A)
 return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*prod(A[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def check(z,y):
 A=[[2*(i==j)-1-z[i]*z[j]-y[i]*y[j] for j in range(3)] for i in range(3)]
 for q in (z,y):
  assert all(0<=x<=1 for x in q)
  assert sum((q[i]-q[j])**2 for i in range(3) for j in range(i+1,3))<=2
  assert 3*(q[0]-q[1])**2+(q[0]+q[1]-2*q[2])**2<=4
 s,t,Z=z[0]-z[1],z[0]+z[1]-2*z[2],sum(z)
 S,U,Y=y[0]-y[1],y[0]+y[1]-2*y[2],sum(y)
 a,d,b=4-s*s-S*S,12-t*t-U*U,-s*t-S*U
 c,e,f=-s*Z-S*Y,-t*Z-U*Y,-3-Z*Z-Y*Y
 D=a*d-b*b;K=d*c*c-2*b*c*e+a*e*e
 assert D==48-4*(3*(s*s+S*S)+t*t+U*U)+(s*U-S*t)**2>=16 and a>=Q(4,3)
 assert a*K==(a*e-b*c)**2+D*c*c>=0
 assert det([[a,b,c],[b,d,e],[c,e,f]])==f*D-K==36*det(A)<0
 H=[[2*(i==j)-1-z[i]*z[j] for j in range(3)]+[-y[i]] for i in range(3)]+[[-x for x in y]+[1]]
 assert det(H)==det(A)<0
 return H
count=0
for row in product([Q(0),Q(1,3),Q(2,3),Q(1)],repeat=6):
 check(row[:3],row[3:]);count+=1
for _ in range(3000):
 row=[Q(R.randrange(101),100) for i in range(6)];check(row[:3],row[3:]);count+=1
print('cube exact Schur and congruence',count)
n=0
for _ in range(1500):
 u=[R.randrange(1,11) for i in range(3)]
 p=[R.randrange(1,a+1) for a in u]
 x=Q(R.randrange(3,10),2)
 cosh=lambda k:(x**k+x**(-k))/2
 sinh=lambda k:(x**k-x**(-k))/2
 C=[cosh(k) for k in u]
 z=[sinh(u[i])/C[i] for i in range(3)]
 y=[cosh(p[i])/C[i] for i in range(3)]
 H=check(z,y)
 G=[[Q(1) if i==j else -cosh(u[i]+u[j]) for j in range(3)]+[-cosh(p[i])] for i in range(3)]+[[-cosh(k) for k in p]+[Q(1)]]
 scales=C+[Q(1)]
 assert all(G[i][j]==scales[i]*H[i][j]*scales[j] for i in range(4) for j in range(4))
 assert det(G)==prod(C)**2*det(H)<0
 T=2*sum(u);M=max(u[i]+u[j]+p[k] for i,j,k in [(0,1,2),(0,2,1),(1,2,0)])
 assert T>=2*M
 n+=1
print('actual cosh triangle-dominant Gram panels',n)
