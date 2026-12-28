# Independent coefficient and equality audit for generalized Choi cubic.
import sympy as S
from fractions import Fraction as F
from itertools import product
r,x,y,z,u,v,w=S.symbols('r x y z u v w')
D=r*r-r+1;d=2*r*r-3*r+2
R=[d*x+y+r*r*z,r*r*x+d*y+z,x+r*r*y+d*z]
P=S.Poly(R[0]*R[1]*R[2]-D*(x*R[1]*R[2]+y*R[2]*R[0]+z*R[0]*R[1]),r,x,y,z)
assert S.expand(P.as_expr().subs({x:y,y:z,z:x},simultaneous=True)-P.as_expr())==0
rhs=(r-1)**2*((r*u-v)**2*(r*r*v+u)+w*D**2*(u*u-u*v+v*v))
assert S.Poly(P.as_expr().subs({x:w+u,y:w+v,z:w})-rhs,r,u,v,w).is_zero
count=zero=0
for a,b in [(1,2),(2,3),(4,5),(99,100)]:
 q=F(a,b);D0=q*q-q+1;d0=2*q*q-3*q+2
 def val(x,y,z):
  A=d0*x+y+q*q*z;B=q*q*x+d0*y+z;C=x+q*q*y+d0*z
  return A*B*C-D0*(x*B*C+y*C*A+z*A*B)
 for a,b,c in product(range(9),repeat=3):
  if a==b==c==0:continue
  p=[F(a,7),F(b,7),F(c,7)];j=p.index(min(p));p=p[j+1:]+p[:j+1]
  U,V,W0=p[0]-p[2],p[1]-p[2],p[2];v0=val(*p)
  assert v0>=0 and (v0==0)==((W0>0 and U==V==0)or(W0==0 and V==q*U));count+=1
 for k in range(1,13):
  assert val(k,k,k)==val(k,q*k,0)==val(0,k,q*k)==val(q*k,0,k)==0;zero+=4
print('PASS symbolic cyclic/expanded identity,',count,'rational inputs,',zero,'literal zero rays')
