#!/usr/bin/env python3
"""Exact controls for gauge-free signed third-edge covariance."""
from fractions import Fraction as F
from random import Random
rng=Random(20261229)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def scale(x,k): return tuple(a*k for a in x)
def cc(x): return x[0],-x[1]
def cm(x,y): return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]
def circle(t): return (1-t*t)/(1+t*t),2*t/(1+t*t)
def randf(): return F(rng.randrange(-40,41),rng.randrange(1,41))
for j in range(8192):
    A,B,p,q=(circle(randf()) for _ in range(4))
    a,b,t,s=randf(),randf(),abs(randf()),abs(randf())
    if j%7==0:t=F(0)
    if j%11==0:s=F(0)
    za0=cm(A,(a,-t));zb0=cm(B,(b,-s))
    # Each nonzero coefficient has symbolic factor sqrt(6); products
    # therefore multiply by 6 exactly.
    za,wa,zb,wb=cm(A,p),cm(A,cc(p)),cm(B,q),cm(B,cc(q))
    BA=sub(scale(za0,6),scale(cm(cm(za,wa),cc(za0)),6))
    BB=sub(scale(zb0,6),scale(cm(cm(zb,wb),cc(zb0)),6))
    L=scale(add(cm(za,cc(zb)),cm(wa,cc(wb))),6)
    C=cm(q,cc(p))[0]
    assert BA==scale(cm(A,(0,-t)),12)
    assert BB==scale(cm(B,(0,-s)),12)
    assert cm(cm(L,cc(BA)),BB)==(1728*t*s*C,0)
print("8192 exact rational signed third-edge controls PASS (including zero offsets)")
