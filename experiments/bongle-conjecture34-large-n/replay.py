#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import product, permutations
import sympy as s

# Exact positive tangent-half-angle variables; no numerical approximations.
r,p=s.symbols('r p', positive=True)
R,T=r*r,p*p
a=(R+T)/(R-T)
b=2*(R-T)/(1+T)
G=s.Matrix([[1,-a,-1,-1],[-a,1,-1,-1],[-1,-1,0,-b],[-1,-1,-b,0]])
P=G.inv().applyfunc(s.factor)
# For symmetric pairs equal diagonal entries, normalized cosines reduce to ratios.
assert s.simplify(-P[0,1]/P[0,0]-(1-R)/(1+R))==0
assert s.simplify(-P[2,3]/P[2,2]-(1-T)/(1+T))==0
assert s.simplify(b/2-((1-T)/(1+T)-(1-R)/(1+R))/(1+(1-R)/(1+R)))==0
# Derivatives using dr/dD=(1+r^2)/2, dp/dA=(1+p^2)/2.
Q=s.log((R-T)/(1+T))
Q_D=s.factor(s.diff(Q,r)*(1+R)/2)
assert s.simplify(Q_D-r*(1+R)/(R-T))==0
# Q_D-(2/sin D) has positive rational numerator p^2(1+r^2).
assert s.simplify(Q_D-(1+R)/r-p*p*(1+R)/(r*(R-T)))==0
L=2*s.atanh(p/r)
L_A=s.factor(s.diff(L,p)*(1+T)/2)
assert s.simplify(L_A-r*(1+T)/(R-T))==0
# L_A - 1/r has positive numerator p²(1+r²).
assert s.simplify(L_A-1/r-p*p*(1+R)/(r*(R-T)))==0
# Opposite mixed derivative equality for Schläfli.
assert s.simplify(s.diff(L,r)*(1+R)/2-s.diff(Q,p)*(1+T)/2)==0
print('PASS exact symmetric Gram ratios, Schlaefli derivatives and uniform Hessian signs')

# Rational constants supporting W(0,pi/2) < 2 v3 and large-n comparison.
assert F(22,7)**2<10
assert F(22,7)*F(6,5)/12<F(1,3)
assert sum(F(6,5)**i/s.factorial(i) for i in range(4))>3
assert F(173,100)**2<3
assert F(3,4)*F(173,100)*(F(3,4)+F(1,16)-F(1,25))==F(160371,160000)>1
assert F(30)*10/300==1
assert F(27,300)<F(9,8)
assert F(9)*10/16<6
# Validate polynomial identities driving d_c*d_e, m^2/(m-1), and comparison.
n,k,m=s.symbols('n k m', integer=True)
assert s.expand((n+k)*(2*n-k)-2*n*n)==s.expand(k*(n-k))
assert s.expand(9*n*n-4*(n+k)*(2*n-k))==s.expand((n-2*k)**2)
assert s.expand(2*m*(m-1)-m*m)==s.expand(m*(m-2))
print('PASS exact constants: v3>1, cap, n>=300 FKP strict, adjacent comparison')

# Exact discrete controls: actual source formula and adjacent inequality (not an
# exhaustive independent reconstruction of the face gluing; primary gives counts).
panels=0
for n0 in [*range(300,450),500,1000,4500,10**4,10**6]:
    for k0 in range(n0//2) if n0<=4500 else [0,1,n0//4,n0//2-2,n0//2-1]:
        c,e=n0+k0,2*n0-k0;m0=e-c
        assert m0>=2 and c*e>=2*n0*n0 and 4*c*e<=9*n0*n0
        assert F(27,2)*m0*m0/n0**5 < F(9,8)*(m0-1)/n0**3
        panels+=1
print('PASS',panels,'exact adjacent-k panels (analytic identities cover all n>=300)')

# Oriented transverse rays: deterministic exact checks of the sign rule and
# origin-in-triangle barycentric certificate for positive cyclic sectors.
rays=[(x,y)for x,y in product(range(-2,3),repeat=2)if (x,y)!=(0,0)]
def cross(u,v):return u[0]*v[1]-u[1]*v[0]
positive=0
for u,v,w in permutations(rays,3):
    c1,c2,c3=cross(u,v),cross(v,w),cross(w,u)
    if min(c1,c2,c3)>0:
        positive+=1
        # Exact positive barycentric combination: c2*u+c3*v+c1*w=0.
        assert all(c2*u[i]+c3*v[i]+c1*w[i]==0 for i in range(2))
print('PASS',positive,'strict positive oriented cyclic ray triples')
