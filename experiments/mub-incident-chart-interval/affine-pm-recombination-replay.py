#!/usr/bin/env python3
from fractions import Fraction as F
from random import Random
r=Random(20261229)
def rand():return F(r.randrange(-40,41),r.randrange(1,41))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def cm(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cc(a):return a[0],-a[1]
def rot(a):return -a[1],a[0]
def ns(a):return a[0]*a[0]+a[1]*a[1]
def coeff(p,q):
    z=cm(p,cc(q));return (2*z[0],-2*z[1],ns(p)+ns(q)-6)
for _ in range(8192):
    pr,pi,qr,qi=((rand(),rand()) for j in range(4))
    plus=coeff(add(pr,rot(pi)),add(qr,rot(qi)))
    minus=coeff(add(cc(pr),rot(cc(pi))),add(cc(qr),rot(cc(qi))))
    A=add(cm(pr,cc(qr)),cm(pi,cc(qi)))
    B=sub(cm(pi,cc(qr)),cm(pr,cc(qi)))
    D=add(cm(pr,cc(pi)),cm(qr,cc(qi)))[1]
    avg=(2*A[0],-2*B[0],ns(pr)+ns(pi)+ns(qr)+ns(qi)-6)
    diff=(-B[1],-A[1],D)
    assert tuple((a+b)/2 for a,b in zip(plus,minus))==avg
    assert tuple((a-b)/4 for a,b in zip(plus,minus))==diff
print("8192 exact rational Fourier affine row recombination panels PASS")
