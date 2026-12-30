# Exact quaternion swapped-overlap cofactor and pure-imaginary Gram check.
import sympy as s
A,B,C,D=s.symbols('A B C D',complex=True)
re=s.re
norm=lambda z:z*s.conjugate(z)
vals={}
for p in (-1,1):
 for q in (-1,1):
  vals[p,q]=(norm(A+p*q*s.conjugate(B))+norm(q*C-p*s.conjugate(D)))/4
coef=s.expand(sum(p*q*vals[p,q] for p,q in vals)/4)
assert s.simplify(s.expand_complex(coef-(re(A*B-C*D)/2)))==0
x,y,z=s.symbols('x y z',real=True)
I=s.I
M=s.Matrix([[1,I*x,-I*z],[-I*x,1,I*y],[I*z,-I*y,1]])
assert s.expand(M.det())==1-x*x-y*y-z*z
assert s.simplify(M.det().subs({x:1/s.sqrt(3),y:-1/s.sqrt(3),z:1/s.sqrt(3)}))==0
print('Exact signed quaternion norm coefficient and pure-imaginary Gram determinant PASS')
