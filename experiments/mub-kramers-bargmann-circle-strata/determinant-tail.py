import sympy as S
k,l,m,a,b,c,e,f,g = S.symbols('k l m a b c e f g')
def det(x,y,z): return 1-x*x-y*y-z*z+2*x*y*z
avg=S.expand((det(k+a,l+b,m+c)+det(k-a,l-b,m-c))/2)
assert S.expand(avg-(1-k*k-l*l-m*m-a*a-b*b-c*c+2*(k*l*m+k*b*c+l*a*c+m*a*b)))==0
u,U,A,z=S.symbols('u U A z')
assert S.expand((U-u)*(U+u+6)-2*(A-3)*u-3*(2*z-z*z)-(U*U+6*U-3)+(u*u+2*A*u-3*(1-z)**2))==0
q=S.sqrt(3)
assert S.simplify((2*q-3)**2+6*(2*q-3)-3)==0
from fractions import Fraction as F
assert F(3,2)**2<3<F(7,4)**2
assert F(173,100)**2<3
assert F(4)*F(4)*2<36
assert F(1,20000)<F(1,140)**2
assert F(27,50)+F(6,140)+F(7,20000)+F(2,400000000)<F(3,5)
print('PASS average determinant, root defect, exact explicit asymptotic chamber')
