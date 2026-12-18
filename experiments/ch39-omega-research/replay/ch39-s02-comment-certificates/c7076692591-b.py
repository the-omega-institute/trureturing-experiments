from flint import arb,acb,ctx
from math import factorial
ctx.prec=100
pi=arb.pi()
def g(t,analytic):
    s=acb(arb(1)/2)+t*1j
    h=s/2
    return t**9*s*(s-1)*(-h*pi.log()).exp()*h.gamma()*s.zeta()/2
S=sum((acb.integral(g,i,i+1,abs_tol=arb('1e-9'),rel_tol=arb('1e-13')) for i in range(128)),acb(0))
# Gamma rotate its Laplace ray by pi/3, cos(pi/3)=1/2
# t>=128: |s-1|=|s|<=2t, |eta(s)|<=2|s|, 1/(sqrt(2)-1)<3.
# Gamma(1/4)2^(1/4)<5; pi^(-1/4)<1, xi bounded by 120*t^3*exp(-t/2)
assert (arb(1)/4).gamma()*arb(2)**(arb(1)/4)<5
T=arb(120)*2*(-arb(64)).exp()*sum(arb(factorial(12))/factorial(12-j)*128**(12-j)*2**j for j in range(13))
print(S,T)
assert S.real+T<0
