import sympy as s
from fractions import Fraction as Q
u,v,w,L=s.symbols('u v w L',real=True)
# rank-one phase unitary: for squared weights p_i, diagonal squared magnitude
# uses Re(k)=-|k|²/2. Complementary offdiag squared magnitude L*p_j*p_k.
p,q=s.symbols('p q',real=True)
r=1-p-q
assert s.expand(1-L*p*(1-p)-L*q*r-(1-L*(p*q+p*r+q*r)))==0
# all equal has pair sum1/3, strict nonuniform pair sum <1/3
assert s.expand(s.Rational(1,3)-(p*q+p*r+q*r)-((p-Q(1,3))**2+(q-Q(1,3))**2+(r-Q(1,3))**2)/2)==0
# literal compression norm for E phase: j part (1-p)+p(cos2theta+i sin2theta)
a,b,l=s.symbols('a b l',real=True)
# cos2theta=1-2a with a=sin²theta; b²=4a(1-a)
expr=l*l*(2*p-1)**2+(1-l*l)*((1-p+p*(1-2*a))**2+4*p*p*a*(1-a))
assert s.expand(expr-(1-4*p*(1-p)*(l*l+(1-l*l)*a)))==0
# same p(1-p) equivalence factors; if p+q=1 no positive third weight.
assert s.expand((p*(1-p)-q*(1-q))-(p-q)*(1-p-q))==0
# Exact polynomial elimination of two row phases via product sine/cosine.
a,b,z,cross=s.symbols('a b z cross',real=True)
assert s.expand(((1-2*z)-(1-2*a)*(1-2*b))**2-4*(a+b-z-2*a*b)**2)==0
# Since cos2phi-cos2theta*cos2psi = sin2theta*sin2psi, its square is 16ab(1-a)(1-b).
for th,ps in [(s.pi/6,s.pi/2),(s.pi/3,-s.pi/6),(s.pi/2,0)]:
    A=s.sin(th)**2;B=s.sin(ps)**2;Z=s.sin(ps-th)**2
    assert s.simplify((A+B-Z-2*A*B)**2-4*A*B*(1-A)*(1-B))==0
print('PASS exact qutrit rank-one phase diagonal identity, strict sine gap and compression polynomial')
