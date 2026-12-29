#!/usr/bin/env python3
# Exact symmetric cubic remainder and global reciprocal-product contradiction.
import sympy as s
from fractions import Fraction as Q
from itertools import product
t,u,r,E,F,G,p,q,x,y,z=s.symbols('t u r E F G p q x y z', real=True)
H=9*t*t*u*u*(t*t+u*u-2)+3*(t*t+u*u)-2-9*t*u*(1-t*t)*(1-u*u)
Hs=9*p*p*q*q+9*p*p*q+3*p*p-27*q**3-36*q*q-15*q-2
assert s.expand(H-Hs.subs({p:t+u,q:t*u}))==0
R=s.rem(Hs.subs({p:E-r,q:F-r*(E-r)}).expand(),r**3-E*r*r+F*r-G,r).expand()
C0=-9*E**3*G+9*E**2*F**2+9*E**2*F+3*E**2+36*E*F*G+18*E*G-27*F**3-36*F**2-15*F-18*G**2-2
K=E**3-3*E*F-E+3*G
C1=-9*(F+1)*K
C2=3*(3*E**2*F+3*E**2+3*E*G-9*F**2-12*F-4)
assert s.expand(R-C0-C1*r-C2*r*r)==0
assert s.expand((C2/3-E*K)+(E*E-3*F-2)**2)==0
assert s.expand(C2.subs(F,-1)-3*(3*E*G-1))==0
assert s.expand(C0.subs(F,-1)-(-2-18*G*G)-(3*E*G-1)*(-3*E*E-6))==0
assert s.expand(K-(E*(E*E-3*F-2)+E+3*G))==0
assert s.expand((t+u+r)**2-2*(t*u+t*r+u*r)-(t*t+u*u+r*r))==0
# Nonvacuous signed local algebraic triple by exact intervals.
vals={E:s.Rational(1,2),F:-s.Rational(7,12),G:-s.Rational(1,6)}
assert all(s.expand(z.subs(vals))==0 for z in [C0,C1,C2])
P=12*r**3-6*r*r-7*r+2
assert s.expand(P-12*(r**3-E*r*r+F*r-G).subs(vals))==0
for l,h in [(Q(-4,5),Q(-3,5)),(Q(1,5),Q(3,10)),(Q(9,10),Q(99,100))]:
    assert P.subs(r,l)*P.subs(r,h)<0
# Exact global estimate identity and edge reciprocity.
S=x+y+z; X=x*y+x*z+y*z; Y=x*y*z
assert s.expand((1-x)*(1-y)*(1-z)-(1-S+X-Y))==0
assert s.expand((1+3*x)*(1+3*y)*(1+3*z)-(12*S-8+36*Y)-9*(1-x)*(1-y)*(1-z))==0
f=lambda a:(1-a)/(1+3*a)
assert s.cancel((1+3*x)*(1+3*f(x))/4-1)==0
assert s.cancel(f(f(x))-x)==0
print("exact H symmetric expansion, cubic remainder, F=-1 and decisive square identities: PASS")
print("three disjoint exact local nonvacuous cubic intervals: PASS")
values=[Q(i,21) for i in range(1,21)]
panels=0; strict=0
for v in product(values, repeat=3):
    sm=sum(v); pr=v[0]*v[1]*v[2]
    pair=v[0]*v[1]+v[0]*v[2]+v[1]*v[2]
    assert pair>=sm-1+pr
    mul= (1+3*v[0])*(1+3*v[1])*(1+3*v[2])
    assert mul>=12*sm-8+36*pr
    if sm>=Q(4,3):
        assert mul>8
        strict+=1
    panels+=1
for a in values:
    assert (1+3*a)*(1+3*f(a))/4==1
print(f"exact rational product controls: {panels} panels, {strict} strict S>=4/3 cases, {len(values)} reciprocal edges PASS")
