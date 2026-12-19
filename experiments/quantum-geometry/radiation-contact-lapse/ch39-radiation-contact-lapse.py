from fractions import Fraction as Q
from math import isqrt

scale=10**8
def sqrt_lo(x):
    v=x*scale*scale
    return Q(isqrt(v.numerator//v.denominator),scale)
def sqrt_hi(x):
    return sqrt_lo(x)+Q(1,scale)
def cert(delta,L,X,n):
    margins=[]
    for i in range(n):
        left=Q(-1)+Q(2*i,n)
        right=Q(-1)+Q(2*(i+1),n)
        cabs=0 if left<=0<=right else min(abs(left),abs(right))
        y_min=sqrt_lo(Q(9)+delta*delta*cabs*cabs)
        if left>=0:
            y_for_A=sqrt_hi(Q(9)+delta*delta*left*left)
        else:
            y_for_A=sqrt_lo(Q(9)+delta*delta*left*left)
        A=delta*(1-delta*left/y_for_A)+L
        low=2*y_min*L+L*L*(1-right)
        quadratic=X*(1+right)*A*A/6
        linear=None if right==1 else 2*sqrt_hi(X)*sqrt_hi((1+right)/(1-right))*A
        upper=quadratic if linear is None else min(quadratic,linear)
        margins.append(low-upper)
    return min(margins)
delta, L, X = Q(20), Q(15), Q(7)
margin=cert(delta,L,X,32)
assert margin>26
t_lower=delta/sqrt_hi(9+delta*delta)
assert X*t_lower*(1+t_lower)>12
print(f"Certified normalized subsolution margin > {float(margin):.8f}")
print(f"Opposite endpoint singularity parameter > {float(X*t_lower*(1+t_lower)):.8f}")
