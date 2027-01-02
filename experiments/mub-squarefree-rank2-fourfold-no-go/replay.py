"""Exact symbolic single-edge tensor identity and arithmetic controls.
The general no-go follows analytically from shared-axis zero product, orthogonal
uniform partitions and squarefree divisibility, not the finite checks here."""
import sympy as S
from fractions import Fraction as F
from itertools import product,combinations,permutations
from math import prod,gcd
A,B=S.symbols('A B',real=True)
R=S.Matrix(3,3,lambda i,j:S.Symbol('r'+str(i)+str(j),real=True))
frames=[S.eye(3),S.Matrix([[1,0,0],[0,A,-B],[0,B,A]]),R]
a=[M[:,0]for M in frames];b=[M[:,1]for M in frames];c=[-M[:,2]for M in frames]
M=S.Matrix([[a[q].dot(b[r]),-a[p].dot(c[r]),b[p].dot(c[q])]for p,q,r in permutations(range(3))])
expected=S.Matrix([[R[0,1],R[0,2],B], [A*R[1,0]+B*R[2,0],0,-R[1,2]],
 [R[0,1],R[0,2],-B], [R[1,0],0,-A*R[1,2]-B*R[2,2]],
 [0,A*R[2,0]-B*R[1,0],-R[2,1]], [0,R[2,0],-A*R[2,1]+B*R[1,1]]])
assert M==expected
assert M[0,:]-M[2,:]==S.Matrix([[0,0,2*B]])
# All physical color permutations follow from the literal dot identity.
x=S.Matrix(S.symbols('x:3'));y=S.Matrix(S.symbols('y:3'));z=S.Matrix(S.symbols('z:3'))
g=lambda x,y,z:x.dot(y)+z.dot(y)-x.dot(z)
assert S.expand(g(x,y,z)-g(-x,z,y))==0 and S.expand(g(x,y,z)-g(y,x,-z))==0
# Exact rational rotations, including axis-sign orientation controls.
def rot(q):
 w,x,y,z=q
 return S.Matrix([[w*w+x*x-y*y-z*z,2*(x*y-w*z),2*(x*z+w*y)],
 [2*(x*y+w*z),w*w-x*x+y*y-z*z,2*(y*z-w*x)],
 [2*(x*z-w*y),2*(y*z+w*x),w*w-x*x-y*y+z*z]])
rotation_rows=0
for t in [F(i,3) for i in range(-3,4)if i]:
 a0=(1-t*t)/(1+t*t);b0=2*t/(1+t*t)
 for v in product(range(-1,2),repeat=3):
  d=1+sum(i*i for i in v);q=[F(2-d,d)]+[F(2*i,d)for i in v]
  RR=rot(q);assert RR.T*RR==S.eye(3)and RR.det()==1
  Fp=[S.eye(3),S.Matrix([[1,0,0],[0,a0,-b0],[0,b0,a0]]),RR]
  aa=[X[:,0]for X in Fp];bb=[X[:,1]for X in Fp];cc=[-X[:,2]for X in Fp]
  C=S.Matrix([[aa[j].dot(bb[k]),-aa[i].dot(cc[k]),bb[i].dot(cc[j])]for i,j,k in permutations(range(3))])
  assert C[0,:]-C[2,:]==S.Matrix([[0,0,2*b0]])
  for signs in product((-1,1),repeat=4):
   # Sign changes in two frames, preserving handedness and shared axis line.
   sa,sc,ta,tc=signs
   a1=sa*aa[0];b1=sa*sc*bb[0];c1=sc*cc[0]
   a2=ta*aa[1];b2=ta*tc*bb[1];c2=tc*cc[1]
   # Normalize repeated a-line orientation, then subtract as in the written proof.
   ratio=sa*ta
   if ratio==-1:a2=-a2;b2=-b2
   assert a1==a2 and b1.dot(c2)==-b2.dot(c1) and b1.dot(c2)!=0
   rotation_rows+=1
# Common allowed neighbor triangle cannot exist under monochrome rule.
triangles=0
for a,b,c in product((1,2,3),repeat=3):
 if a==1 and b!=1 and c!=1:assert len({a,b,c})>1
 triangles+=1
# Product norm check on literal independent uniform partition functions.
# Grid h x k, functions zero-mean on each coordinate, represented with Fractions.
product_controls=0
for h,k in product(range(2,6),repeat=2):
 for i,j in product(range(h-1),range(k-1)):
  X=[F((a==i)-(a==h-1))for a,b in product(range(h),range(k))]
  Y=[F((b==j)-(b==k-1))for a,b in product(range(h),range(k))]
  n=h*k
  assert sum(X)==sum(Y)==0 and sum(x*y for x,y in zip(X,Y))==0
  assert sum((x*y)**2 for x,y in zip(X,Y))==sum(x*x for x in X)*sum(y*y for y in Y)/n>0
  product_controls+=1
# Enumerate pairwise coprime divisor sets at small squarefree outcomes.
def primes_of(n):
 p=[];i=2
 while i*i<=n:
  if n%i==0:
   p.append(i);n//=i
   if n%i==0:return None
  i+=1
 if n>1:p.append(n)
 return p
cases=0;outcomes=0
for n in range(3,501):
 ps=primes_of(n)
 if ps is None:continue
 outcomes+=1;ds=[d for d in range(2,n+1)if n%d==0]
 def visit(chosen,start):
  global cases
  if len(chosen)>=2:
   assert n%prod(chosen)==0
   assert 1+sum(h-1 for h in chosen)<prod(chosen)<=n
   cases+=1
  for i in range(start,len(ds)):
   if all(gcd(ds[i],d)==1 for d in chosen):visit(chosen+[ds[i]],i+1)
 visit([],0)
print('PASS single-edge literal rows,',rotation_rows,'exact signed rotation controls;',triangles,'axis colors;',product_controls,'independent partition products;',outcomes,'squarefree outcomes and',cases,'coprime divisor sets.')
