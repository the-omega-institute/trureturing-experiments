#!/usr/bin/env python3
"""Exact outward fixed-point interval replay for all remaining Bongle 3.4 cases.
No binary floating-point values are used for any mathematical assertion.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

S=10**16
def ceildiv(a,b): return -((-a)//b)
class I:
    def __init__(self,l=0,u=None,raw=False):
        if raw:
            self.l,self.u=l,u
        else:
            l,u=F(l),F(l if u is None else u)
            self.l=l.numerator*S//l.denominator
            self.u=ceildiv(u.numerator*S,u.denominator)
        assert self.l<=self.u
    @staticmethod
    def of(x): return x if isinstance(x,I) else I(x)
    def __add__(a,b):
        b=I.of(b);return I(a.l+b.l,a.u+b.u,raw=True)
    __radd__=__add__
    def __neg__(a):return I(-a.u,-a.l,raw=True)
    def __sub__(a,b):return a+-I.of(b)
    def __rsub__(a,b):return I.of(b)+-a
    def __mul__(a,b):
        b=I.of(b);t=[x*y for x in (a.l,a.u)for y in (b.l,b.u)]
        return I(min(t)//S,ceildiv(max(t),S),raw=True)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I.of(b)
        assert b.l>0 or b.u<0
        if b.u<0:return (-a)/(-b)
        vals=[F(x*S,y)for x in (a.l,a.u)for y in (b.l,b.u)]
        l,u=min(vals),max(vals)
        return I(l.numerator//l.denominator,ceildiv(u.numerator,u.denominator),raw=True)
    def __rtruediv__(a,b):return I.of(b)/a
    def square(a):
        vals=[a.l*a.l,a.u*a.u]
        low=0 if a.l<=0<=a.u else min(vals)
        return I(low//S,ceildiv(max(vals),S),raw=True)
    def bounds(a):return (F(a.l,S),F(a.u,S))

def arctan_bounds(q,m=32):
    # even m yields lower alternating sum; next positive term bounds remainder.
    lo=sum((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(m))
    return lo,lo+q**(2*m+1)/F(2*m+1)
a,b=arctan_bounds(F(1,5))
c,d=arctan_bounds(F(1,239))
PI=I(16*a-4*d,16*b-4*c)
assert PI.l>3*S and PI.u*7<22*S
assert PI.square().u<10*S
# sqrt(3) exact fixed point enclosure by integer squares
from math import isqrt
r=isqrt(3*S*S)
SQ3=I(r,r+1,raw=True)
assert SQ3.l*10>17*S and SQ3.u*4<7*S

def sc(x,odd):
    # 16 complete alternating Taylor terms; absolute remainder bounded by
    # first omitted term for nonnegative argument <= pi (terms in tail decrease).
    x=I.of(x)
    assert x.l>=0 and x.u<=PI.u
    x2=x.square();term=x if odd else I(1);total=I(0)
    for j in range(16):
        total += term if j%2==0 else -term
        denom=(2*j+2+odd)*(2*j+1+odd)
        term=term*x2/denom
    return total+I(-term.u,term.u,raw=True)
def sin(x):return sc(x,1)
def cos(x):return sc(x,0)
def tan(x):
    c=cos(x);assert c.l>0
    return sin(x)/c

def atanh(x):
    x=I.of(x)
    a=max(abs(x.l),abs(x.u))
    assert a*4<3*S # series bound uniform in every use here
    x2=x.square();power=x;total=I(0)
    upper=I(1);z2=I(a,a,raw=True).square()
    for j in range(24):
        total += power/(2*j+1);power=power*x2
        upper*=z2
    # tail <= a^49/[49(1-a^2)]
    tail=(upper*I(a,a,raw=True)/(49*(1-z2))).u
    return total+I(-tail,tail,raw=True)
def log(x):
    x=I.of(x);assert x.l>0
    return 2*atanh((x-1)/(x+1))

N=2048
@lru_cache(None)
def L(a,d=F(2,3)):
    # L(A,D)=integral_0^A artanh(tan(t/2)/tan(D/2)) dt.
    A=PI*a;D=PI*d
    denom=tan(D/2)
    assert denom.l>0
    # mathematical integrand monotonic; left/right Riemann sums bound integral
    lo=I(0);hi=I(0)
    for j in range(N+1):
        y=atanh(tan(A*F(j,2*N))/denom)
        if j<N:lo+=y
        if j>0:hi+=y
    step=A/N
    return I((step*lo).l,(step*hi).u,raw=True)

@lru_cache(None)
def J(d):
    # integral_D0^D log tan(t/2) dt; integrand monotonically increasing.
    d0=F(2,3)
    if d==d0:return I(0)
    l,h=min(d,d0),max(d,d0);start=PI*l;step=PI*(h-l)/N
    lo=I(0);hi=I(0)
    for j in range(N+1):
        y=log(tan((start+step*j)/2))
        if j<N:lo+=y
        if j>0:hi+=y
    out=I((step*lo).l,(step*hi).u,raw=True)
    return out if d>d0 else -out

@lru_cache(None)
def g(a,d=F(2,3)):
    # -1/2 log[(cos A-cos D)/(1+cos D)].
    return -log((cos(PI*a)-cos(PI*d))/(1+cos(PI*d)))/2

# Exact finite flat exclusion, n=3..9 mixed; no word enumeration necessary.
# d can be either class count of the candidate containing a flat A=D=pi sector.
flat_count=0;worst=I(-100)
for n in range(3,10):
  for k in range(1 if n==3 else 0,n//2+1):
    for d in [n+k,2*n-k]:
        h=3*n-d;R=3*n-1
        gp,gh=g(F(1,d-1)),g(F(2,h))
        gb=((d-1)*gp+h*gh)/R
        # V0=5v3/3>5/3, so the expression below bounds upper minus S from above.
        delta=-I(F(5,3))+d*L(F(2,d))-(d-1)*L(F(1,d-1))-gb*PI/3-PI.square()/(18*R)+F((d-1)*h,2*R)*(gp-gh).square()
        assert delta.u<0,(n,k,d,delta.bounds())
        if delta.u>worst.u:worst=delta
        flat_count+=1
print('PASS',flat_count,'finite mixed and n>=4 all-outie flat exclusions, worst upper <',worst.bounds()[1])

# Exact four comparisons for n=4,5 (n>=6 follows analytic rational ratio).
small_count=0;small_margin=I(100)
for n in [4,5]:
    for k in range(n//2):
        c,e=n+k,2*n-k
        gap=c*L(F(2,c))+e*L(F(2,e))-(c+1)*L(F(2,c+1))-(e-1)*L(F(2,e-1))
        correction=F(c*e,6*n)*(g(F(2,c))-g(F(2,e))).square()
        margin=gap-correction
        assert margin.l>0,(n,k,margin.bounds())
        if margin.l<small_margin.l:small_margin=margin
        small_count+=1
print('PASS',small_count,'adjacent n4/5 comparisons, min lower >',small_margin.bounds()[0])

# n=3 all-outie class sizes 3,6; choose relaxed D_c=4pi/5, D_e=3pi/5.
# 3D_c+6D_e=6pi. Vol upper via D strong concavity at this reference, vs
# k=1 actual candidate lower. The common 9V0 cancels.
dc,de=F(4,5),F(3,5)
assert 3*dc+6*de==6
margin=3*(J(dc)+L(F(2,3),dc))+6*(J(de)+L(F(1,3),de))-4*L(F(1,2))-5*L(F(2,5))-(g(F(2,3),dc)-g(F(1,3),de)).square()
assert margin.l>0,margin.bounds()
print('PASS n3 comparison, margin lower >',margin.bounds()[0])

# Uniform constants for n>=10 candidate volume and n>=6 comparison.
C=F(25,24)*F(20,19)*F(10,17)
assert F(11,35)*F(20,19)*F(10,17)<F(1,5)
assert 15*C/10<1
assert F(35,4)*(F(1,10)+F(1,144))<1
print('PASS uniform rational constants, all remaining n by analytic inequalities')
