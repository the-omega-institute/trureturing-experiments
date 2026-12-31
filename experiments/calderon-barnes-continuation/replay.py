#!/usr/bin/env python3
from collections import Counter
from fractions import Fraction
from itertools import product
import mpmath as mp
def gm(x,y):
    a,b=x;c,d=y;return a*c-b*d,a*d+b*c
def gd(x,y):
    a,b=x;c,d=y;z=c*c+d*d;return Fraction(a*c+b*d,z),Fraction(b*c-a*d,z)
def prodg(xs):
    p=(1,0)
    for x in xs:p=gm(p,x)
    return p
def signed_corner(w,C,D,L):
    # Truncation of the double-zeta four-corner mixed difference on a sufficiently
    # large common domain. Intersect all shifted lattice quadrants with common box.
    a,b=w;cnt=Counter()
    for s,t,sign in [(C,0,1),(0,D,1),(C,D,-1),(0,0,-1)]:
        for x,y in product(range(s,L),range(t,L)):cnt[a+x,b+y]+=sign
    return {k:v for k,v in cnt.items() if v}
exact=0
for A in range(1,9):
 for B in range(1,9):
  for C in range(A+1):
   for D in range(B+1):
    w=(A-C+1,B-D+1);z=(1,1)
    cn=signed_corner(w,C,D,max(C,D)+3);cd=signed_corner(z,C,D,max(C,D)+3)
    assert cn=={(w[0]+x,w[1]+y):-1 for x,y in product(range(C),range(D))}
    assert cd=={(1+x,1+y):-1 for x,y in product(range(C),range(D))}
    ret=gd(prodg(cn),prodg(cd))
    direct=gd(prodg(product(range(A-C+1,A+1),range(B-D+1,B+1))),prodg(product(range(1,C+1),range(1,D+1))))
    assert ret==direct
    exact+=1
# Independent evaluation of the mixed Barnes zeta Mellin integral.
# The four Laurent singular parts cancel, giving a rapidly convergent integral
# for log R itself. This avoids numerically subtracting large individual Γ₂ values.
mp.mp.dps=55
theta=mp.exp(-mp.j*mp.pi/4);a=theta;b=mp.j*theta
cache={}
def R(A,B,C,D):
    key=str((A,B,C,D))
    if key in cache:return cache[key]
    z=theta*(1+mp.j);w=theta*(1+mp.j+A-C+mp.j*(B-D))
    def f(t):
        if t==0:return (w-z)*C*D
        return (mp.exp(-z*t)-mp.exp(-w*t))*mp.expm1(-a*C*t)*mp.expm1(-b*D*t)/(t*mp.expm1(-a*t)*mp.expm1(-b*t))
    ans=mp.exp(mp.quad(f,[0,1,4,16,mp.inf]))
    cache[key]=ans;return ans
def er(x,y):return abs(x-y)/max(1,abs(y))
num=0;maxerr=mp.mpf(0)
for A,B,C,D in [(2,2,1,1),(3,2,2,1),(3,3,2,2)]:
    z=gd(prodg(product(range(A-C+1,A+1),range(B-D+1,B+1))),prodg(product(range(1,C+1),range(1,D+1))))
    exactval=mp.mpc(mp.mpf(z[0].numerator)/z[0].denominator,mp.mpf(z[1].numerator)/z[1].denominator)
    e=er(R(A,B,C,D),exactval);maxerr=max(e,maxerr);assert e<mp.mpf('1e-18');num+=1
# Meromorphic recurrence away from poles, at nonintegral and genuinely complex points.
for A,B,C,D in [(mp.mpf('3.2'),mp.mpf('2.7'),mp.mpf('1.4'),mp.mpf('1.3')),
                 (mp.mpc('3.5','0.15'),mp.mpc('3.1','-0.1'),mp.mpc('1.6','0.05'),mp.mpc('1.7','-0.03'))]:
    W=A-C+1;Y=B-D+1
    col=mp.gamma(B+1-mp.j*W)/mp.gamma(Y-mp.j*W)*mp.gamma(1-mp.j*C)/mp.gamma(D+1-mp.j*C)
    row=mp.gamma(A+1+mp.j*Y)/mp.gamma(W+mp.j*Y)*mp.gamma(1+mp.j*D)/mp.gamma(C+1+mp.j*D)
    for actual,predicted in [(R(A,B,C,D)/R(A,B,C-1,D),col),(R(A,B,C,D)/R(A,B,C,D-1),row)]:
        e=er(actual,predicted);maxerr=max(e,maxerr);assert e<mp.mpf('1e-18');num+=1
print(dict(exact_mixed_difference_panels=exact,numerical_mellin_checks=num,max_relative_error=mp.nstr(maxerr,12)))
print("RESULT PASS")
