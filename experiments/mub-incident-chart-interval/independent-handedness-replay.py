#!/usr/bin/env python3
"""Exact controls of independent second-edge right exchange."""
from fractions import Fraction as F
from random import Random
rng=Random(20261229)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def neg(x): return tuple(-a for a in x)
def cc(x): return x[0],-x[1]
def cm(x,y): return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def ns(x): return sum(a*a for a in x)
def circle(t): return (1-t*t)/(1+t*t),2*t/(1+t*t)
def randf(): return F(rng.randrange(-50,51),rng.randrange(1,51))
def qp(x,y):
    a,b=x;c,d=y
    return add(cm(a,c),neg(cm(b,cc(d)))),add(cm(a,d),cm(b,cc(c)))
def qs(x): return cc(x[0]),neg(x[1])
I=(F(0),F(1)); minusI=neg(I); O=(F(0),F(0)); one=(F(1),F(0))
for _ in range(8192):
    eta=circle(randf())
    c,e,v,u=(randf() for _ in range(4))
    V=((c,-v),cm(eta,(u,e)))
    U=((randf(),randf()),(randf(),randf()))
    K=(O,I); z=(cc(eta),O); neg1=(neg(one),O)
    fac=(O,cm(minusI,eta))
    assert qp(qp(K,z),neg1)==fac
    assert ns(fac[0])+ns(fac[1])==1
    Vp=qp(V,fac)
    assert Vp==((e,-u),cm(neg(eta),(v,c)))
    assert qp(qs(U),Vp)==qp(qp(qs(U),V),fac)
    W=qp(qs(U),V); Wp=qp(W,fac)
    assert Wp== (cm(cm(minusI,cc(eta)),W[1]),cm(cm(minusI,eta),W[0]))
    assert ns(Wp[0])==ns(W[1]) and ns(Wp[1])==ns(W[0])
    p,q=circle(randf()),circle(randf())
    d=cm(cc(p),q)
    assert cm(cc(q),p)==cc(d)
print("8192 exact rational right-exchange, relative-product, and reversed-handedness controls PASS")
