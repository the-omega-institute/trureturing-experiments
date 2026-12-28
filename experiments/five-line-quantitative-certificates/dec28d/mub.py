from fractions import Fraction as F
from itertools import product
from random import Random
def circle(z):
    return ((1-z*z)/(1+z*z),2*z/(1+z*z))
rng=Random(20261228)
for i in range(4096):
    t,a=circle(F(rng.randint(-2,2),2001)); s,b=circle(F(rng.randint(-2,2),2001))
    t0,s0=rng.choice([-1,1]),rng.choice([-1,1])
    t*=t0; s*=s0
    T,x=circle(F(rng.randint(-50,50),rng.randint(1,50)))
    S,y=circle(F(rng.randint(-50,50),rng.randint(1,50)))
    T*=rng.choice([-1,1]);S*=rng.choice([-1,1])
    A=t*T+s*S+a*x+b*y; C=t*S-s*T+a*y-b*x
    B=-T*a+S*b+t*x-s*y; D=S*a+T*b-s*x-t*y
    A0=t0*T+s0*S; C0=t0*S-s0*T; B0=t0*x-s0*y; D0=-s0*x-t0*y
    assert A*A+C*C+B*B+D*D==4
    assert abs(A0*C0)==abs(B0*D0)==abs(x*x-y*y)
    assert A0*A0+C0*C0==4-2*(x*x+y*y)
    assert B0*B0+D0*D0==2*(x*x+y*y)
    for q,q0 in zip((A,B,C,D),(A0,B0,C0,D0)):
        assert abs(q-q0)<=F(1,200)
        assert abs(q*q-q0*q0)<=F(1,50)
# Exact envelope: every v outside (2,12/5) violates |w|<1 and w is decreasing.
def w(v): return 32-F(40,3)*v-F(4,9)*v*v
assert w(F(2))>1 and w(F(12,5))<-1
assert F(8,20)+F(4,50)+F(8*4,3*200)+F(1,200**2)<1
assert F(4,3)*F(1,20)+F(1,200)<F(3,40)
assert (F(3,40)**2)/7<F(1,1000)<F(1,25)**2
assert (F(1,20)**2+F(1,200)**2)/2<F(1,100)
assert F(1,120)+F(1,1000)<F(1,100)
assert F(1,100)/F(99,100)<F(1,50)
assert 1-F(1,50)**2>F(99,100)
assert F(99,100)**3>F(9,25)
assert (F(2)-F(1,25))/2==F(49,50)
assert (F(12,5)+F(1,20)+F(1,25))/2<F(5,4)
assert (F(49,50)-F(1,100))/2>F(12,25)
assert (F(2,5)+F(1,1000))/F(99,100)<F(5,12)
assert 1-F(5,12)**2>F(4,5)
assert F(4,5)*F(12,25)**2>F(4,25)
print("PASS 4096 exact rational criticalization panels, 15 strict rational envelope checks")
