# Independent exact rational moment quadrature and degree control, no floating roots.
import sympy as S
from fractions import Fraction as Q
from itertools import product
x=S.symbols('x');C=dict(quadrature=0,orthogonality=0,polynomial_remainders=0,root_counts=0,moment_entries=0,literal_values=0)
for i in range(24):
 n=5+i%5;nodes=[S.Rational(j,n-1)for j in range(n)];weights=[S.Rational(1+(j*3+i)%7,1+(j+i)%5)for j in range(n)]
 moment=[sum(w*t**k for t,w in zip(nodes,weights))for k in range(9)]
 H=S.Matrix(4,4,lambda a,b:moment[a+b]);coeff=H.inv()*S.Matrix([-moment[4+j]for j in range(4)])
 P=S.Poly(x**4+sum(coeff[j]*x**j for j in range(4)),x,domain=S.QQ)
 def integ(poly):
  return sum(c*moment[j[0]]for j,c in S.Poly(poly,x).terms())
 for k in range(4):assert integ(x**k*P.as_expr())==0;C['orthogonality']+=1
 assert P.count_roots(0,1)==4 and P.eval(0)!=0 and P.eval(1)!=0 and S.gcd(P,P.diff()).degree()==0;C['root_counts']+=1
 for k in range(8):
  q,r=S.div(S.Poly(x**k,x),P);assert integ(r)==moment[k] and integ(q*P)==0;C['polynomial_remainders']+=1
 C['quadrature']+=1
# Arbitrary positive affine ray data; these are rational-function controls,
# not assertions that the test matrices themselves are globally optimal.
for seed in range(35):
 p=[S.Rational(1,6)+x/6,S.Rational(1,3)-x/6,S.Rational(1,2)]
 M=[[S.Rational(3+(3*i+5*j+seed)%11,4+(i+j+seed)%6)for j in range(3)]for i in range(3)]
 r=[sum(M[i][j]*p[j]for j in range(3))for i in range(3)]
 D=S.expand(sum(p[i]*S.prod(r[j]**2 for j in range(3)if i!=j)for i in range(3)))
 for i,j in product(range(3),repeat=2):
  N=S.Poly(S.expand(p[i]*p[j]*S.prod(r[k]**2 for k in range(3)if k!=i)),x)
  L=S.Poly(S.expand(p[i]*p[j]*S.prod(r[k]**(2-int(k==i)-int(k==j))for k in range(3))),x)
  assert N.degree()<=6 and L.degree()<=6;C['moment_entries']+=2
  for s in [S.Rational(0),S.Rational(2,7),S.Rational(1)]:
   rv=[z.subs(x,s)for z in r];pv=[z.subs(x,s)for z in p];T=sum(pv[k]/rv[k]**2 for k in range(3));dv=D.subs(x,s);assert dv>0
   assert N.eval(s)/dv==pv[i]*pv[j]/(rv[i]**2*T)
   assert L.eval(s)/dv==pv[i]*pv[j]/(rv[i]*rv[j]*T);C['literal_values']+=2
print(C)
