#!/usr/bin/env python3
"""Exact controls for actual third-edge rebasing and gauge-free covariance identities."""
from fractions import Fraction as F
from random import Random
rng=Random(20261229)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def scale(x,k): return tuple(a*k for a in x)
def cc(x): return x[0],-x[1]
def cm(x,y): return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]
def ns(x): return sum(a*a for a in x)
def circle(t): return (1-t*t)/(1+t*t),2*t/(1+t*t)
def randf(): return F(rng.randrange(-40,41),rng.randrange(1,41))
def qstar(x): return x[0],-x[1],-x[2],-x[3]
def qm(x,y):
    a,b,c,d=x;e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def unitq():
    a,b,c=(randf() for _ in range(3));n=a*a+b*b+c*c
    return ((1-n)/(1+n),2*a/(1+n),2*b/(1+n),2*c/(1+n))
# Use rational scaled rows of squared norm six by a fixed rational quaternion
# times independently rational unit quaternions. Relative scaled row W/sqrt6
# need not be rational, so check the exact unscaled identities and symbolic
# scalar squared norms/mass multipliers.
for _ in range(4096):
    U=qm((F(2),F(1),F(1),F(0)),unitq())
    V=qm((F(2),F(1),F(1),F(0)),unitq())
    W=qm(qstar(U),V)
    assert ns(U)==ns(V)==6
    assert ns(W)==36
    assert qm(U,W)==scale(V,6)
    assert qm(V,qstar(W))==scale(U,6)
    # Four normalized physical mode phases; actual masses six are introduced
    # as a common symbolic factor sqrt6, which cancels in all identities.
    A,B,p,q=(circle(randf()) for _ in range(4))
    zp,zm,wp,wm=cm(A,p),cm(A,cc(p)),cm(B,q),cm(B,cc(q))
    c=cm(q,cc(p))[0]
    K=cm(cm(wp,zm),cm(cc(wm),cc(zp)))
    L=add(cm(zp,cc(wp)),cm(zm,cc(wm)))
    assert 36*K[0]==36*(2*c*c-1)
    assert 36*ns(L)==144*c*c
    # arbitrary independent constant complex direction gauges
    l,r=circle(randf()),circle(randf())
    Zp,Zm,Wp,Wm=cm(l,zp),cm(l,zm),cm(r,wp),cm(r,wm)
    assert cm(cm(Wp,Zm),cm(cc(Wm),cc(Zp)))==K
    assert ns(add(cm(Zp,cc(Wp)),cm(Zm,cc(Wm))))==ns(L)
    # reverse cyclic direction (swap Fourier signs); quaternion star
    assert cm(cm(wm,zp),cm(cc(wp),cc(zm)))==cc(K)
    assert cm(cm(scale(wp,-1),cc(zp)),cm(cc(scale(wm,-1)),zm))==K
print("4096 exact rational quaternion rebase panels and 4096 independent mode/gauge panels PASS")
