# Exact rational symbolic certificate for single-swap forbidden spectral region.
import sympy as s
from math import comb
C,t,u=s.symbols('C t u')
X=2*t/3
D=1-C
Y=s.Rational(2,3)-X
L1,L2=C*Y,D*X
G=s.Rational(1,3)+L1+L2
A0=s.Rational(2,9)+s.Rational(2,3)*(C*L1+D*L2)
N2=s.Rational(4,9)*(1+C*C+D*D)+s.Rational(2,3)*(L1+L2)
H=s.Rational(1,3)*(s.Rational(2,3)+L1+L2)**2+L1*(s.Rational(1,3)-2*D/3)**2+L2*(s.Rational(1,3)-2*C/3)**2
F=2*N2*G**2+3*A0**2-6*H*G
P=s.Poly(-F.subs(C,s.Rational(1,2)+s.Rational(2,5)*u),u,t)
n,m=P.degree(u),P.degree(t)
assert (n,m)==(4,3)
bs=[sum(P.coeff_monomial(u**a*t**b)*s.Rational(comb(i,a),comb(n,a))*s.Rational(comb(j,b),comb(m,b)) for a in range(i+1) for b in range(j+1)) for i in range(n+1) for j in range(m+1)]
assert min(bs)==s.Rational(313,50625)
print('Exact Bernstein coefficients:',bs)
print('All 20 >=313/50625 PASS')
