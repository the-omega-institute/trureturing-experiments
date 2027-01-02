#!/usr/bin/env python3
import random
from math import gcd
import sympy as s
x=s.symbols('x')
rng=random.Random(270104)
def vp(a,p):
    if a==0:return 10**9
    a=abs(int(a));n=0
    while a%p==0:a//=p;n+=1
    return n
respan=deg0=0
for p in (3,5,7,11):
    for _ in range(180):
        d=rng.randrange(1,5);e=rng.randrange(1,5)
        P=s.Poly(x**d+sum(rng.randrange(-30,31)*x**j for j in range(d)),x)
        Q=s.Poly(x**e+sum(rng.randrange(-30,31)*x**j for j in range(e)),x)
        R=int(s.resultant(P,Q))
        if not R:continue
        for z in range(-12,13):
            assert min(vp(P.eval(z),p),vp(Q.eval(z),p))<=vp(R,p)
            respan+=1
        if _%7==0:
            assert s.resultant(s.Poly(1,x),Q)==1
            deg0+=1
# Constructive Weierstrass preparation modulo p^8 by division and doubling.
prep=0
for p in (3,5,7):
    mod=p**8
    def red(P):
        return s.Poly.from_dict({i:int(c)%mod for i,c in s.Poly(P,x).terms()},x)
    for _ in range(30):
        d=rng.randrange(1,5)
        P=s.Poly(x**d+sum(rng.randrange(p)*x**j for j in range(d)),x)
        F=red(P+s.Poly(p*(x**(d+1)+2*x**(d+2)),x))
        U=s.Poly(1,x)
        for k in (1,2,4):
            E=red(F-U*P)
            assert all(int(c)%(p**k)==0 for c in E.all_coeffs())
            # Inverse of U=1+V mod p^8, finite geometric expansion.
            V=red(U-1); Ui=s.Poly(1,x); term=s.Poly(1,x)
            for __ in range(1,8):
                term=red(-term*V);Ui=red(Ui+term)
            assert red(U*Ui)==s.Poly(1,x)
            a,b=red(Ui*E).div(P)
            # Monic division integral.
            assert all(c.q==1 for c in a.all_coeffs()+b.all_coeffs())
            a,b=red(a),red(b)
            assert all(int(c)%(p**k)==0 for c in a.all_coeffs()+b.all_coeffs())
            U=red(U*(s.Poly(1,x)+a));P=red(P+b)
            assert P.degree()==d and P.LC()==1
            assert all(int(c)%(p**(2*k))==0 for c in red(F-U*P).all_coeffs())
            prep+=1
        assert red(F-U*P).is_zero
# Modular phase contradictions with noninteger center denominator.
phase=0
for ell in (2,3,5,7):
    for m in range(1,5):
        order=ell**m*13
        for q in range(2,31):
            if q%ell:continue
            for a in range(-8,9):
                if gcd(a,q)!=1:continue
                for t in range(8):
                    exponent=q*t-a
                    assert order//gcd(order,exponent)%ell**m==0
                    phase+=1
# Shared generator monomial-affine map preserves Laurent coprimality: example.
Y,Z=s.symbols('Y Z')
P=x+Y+1;Q=Y*Z-2
for l in range(-3,4):
    for N in range(1,5):
        A=P.subs({x:l+N*x,Y:2*Y,Z:3*Z},simultaneous=True)
        B=Q.subs({x:l+N*x,Y:2*Y,Z:3*Z},simultaneous=True)
        assert s.Poly(s.gcd(A,B),x,Y,Z).total_degree()==0
print(f"PASS {respan} resultant valuation bounds, {deg0} degree-zero controls, {prep} preparation doubling steps, {phase} phase exclusion controls, 28 affine Laurent controls")
