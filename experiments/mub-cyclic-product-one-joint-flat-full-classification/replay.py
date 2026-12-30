# Full product-one joint-flat classification: boundary and finite complex checks.
# The nondegenerate symmetric polynomial is replayed independently in
# experiments/mub-global-projective-family-stabilizer/order-three-replay.py.
import sympy as s
from itertools import product
R=s.symbols('R')
assert s.expand((16*R**4-24*R**3-24*R**2+12*R+9).subs(R,-s.Rational(3,4)))==s.Rational(27,16)
# Constant nonzero scalar case r=1/2: G=I-ee^T/4, G^-1 e=4e.
e=s.ones(3,1); G=s.eye(3)-e*e.T/4
assert G.inv()*e==4*e
p,q=s.symbols('p q');v=s.Matrix([p,q,-p-q])
assert s.expand((v.T*G.inv()*v)[0]-(v.T*v)[0])==0
assert s.Rational(3,4)-s.Rational(1,2)==s.Rational(1,4)>0
# Exact cyclic ratio classification in ninth-root exponents. Product-one
# and ratios 1,w,w² force all component phases to be ninth roots.
found=set()
for a,b,c in product(range(9),repeat=3):
 if (a+b+c)%9==0 and {(a-b)%9,(b-c)%9,(c-a)%9}=={0,3,6}:
  found.add((a,b,c))
expected=set()
for eps in (-1,1):
 for lam in range(9):
  if (3*lam+3*eps)%9==0:
   for pos in range(3):
    v=[lam]*3;v[pos]=(lam+3*eps)%9;expected.add(tuple(v))
assert found==expected and len(found)==18
# Three collinear purely imaginary unit factors never multiply to real +1.
for signs in product((-1,1),repeat=3):
 assert s.prod(signs)*s.I**3 in (s.I,-s.I)
print('Exact constant boundary, exceptional denominator, all 18 finite complex tuples PASS')
