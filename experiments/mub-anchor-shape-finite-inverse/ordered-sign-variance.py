import sympy as s
k,v,u,m,t,l=s.symbols('k v u m t l',real=True);R=s.sqrt(3)
A=m**4-m*m*v+4*m*u-v*v/12;B=(1-m)**4-(1-m)**2*v-4*(1-m)*u-v*v/12
assert s.expand((1-m)*A+m*B-(m*(1-m)*(1-3*m*(1-m)-v)-v*v/12))==0
AA=A.subs(m,(1+k)/2);BB=B.subs(m,(1+k)/2)
F=(AA+BB-k*k)**2-4*AA*BB
assert s.expand(F-s.Rational(4,3)*(k*k*v*v+12*u*u+3*k*u*(1-k*k-2*v)))==0
assert s.expand((v*v+12*t*v-12*t*(1-3*t)).subs(v,2*t)-4*t*(16*t-3))==0
G=3*(1-k*k)**2/8-3*(1+k*k)*v/2+12*k*u-v*v/2
assert s.expand(G.subs({k:1-2*l,v:(4*R-6)*l*l,u:0})-l*l*(-48+24*R)*(l-s.Rational(1,2)))==0
assert s.expand((4*R-6)**2+12*(4*R-6)-12)==0
z,c=s.symbols('z c');assert s.expand((z-2*R*c)**2-(z*z+12*c*c-4*R*z*c))==0
print('Exact variance Heron bound, shape-product polynomial, extremal sum factor and AMGM PASS')
