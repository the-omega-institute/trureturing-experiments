#!/usr/bin/env python3
"""Exact rational controls for cap marked-pair rigidity."""
from fractions import Fraction as F
from random import Random
k0=F(63,65);m0=F(479,500);u0=F(717,2500)
assert (3*k0*k0/2-1)-2*m0*(m0*m0-3*k0*k0/4)==F(6404109,10562500000)
assert (3*k0*k0/2-1)/2-u0*(1-u0)==F(11041,1056250000)
assert m0*m0+u0*u0-1==F(57,3125000)
count=0
# Exact grid of all candidate nonnegative m,u,v with u+v=m;
# keep only cap and PSD determinant necessary conditions.
for M in range(0,1001,2):
    for U in range(0,M+1,2):
        V=M-U
        D=M*M+U*U+V*V
        if 2*D*65*65 < 3*63*63*1000*1000: continue
        if 1000**3+2*M*U*V-D*1000<0: continue
        assert F(M,1000)>m0 and F(U,1000)>u0 and F(V,1000)>u0
        count+=1
rng=Random(20261229)
def r():return F(rng.randrange(-30,31),rng.randrange(1,31))
def unitq():
    a,b,c=(r() for _ in range(3)); n=a*a+b*b+c*c
    return ((1-n)/(1+n),2*a/(1+n),2*b/(1+n),2*c/(1+n))
def star(x):return x[0],-x[1],-x[2],-x[3]
def mul(x,y):
    a,b,c,d=x;e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
for _ in range(8192):
    u0r,u1r,v0r,v1r=(unitq() for __ in range(4))
    A=mul(u0r,star(u1r));B=mul(v0r,star(v1r))
    w0,w1=mul(star(u0r),v0r),mul(star(u1r),v1r)
    a,b,c=A[0],B[0],mul(w0,star(w1))[0]
    assert c==mul(A,star(B))[0]
    assert a*a+b*b+c*c-2*a*b*c<=1
print("exact threshold gaps PASS; cap/PSD rational grid panels",count,
      "; 8192 actual unit quaternion row-pair controls PASS")
