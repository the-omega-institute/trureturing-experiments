from math import comb, factorial, prod
from fractions import Fraction as Q
from flint import arb, arb_series, ctx
ctx.prec = 256
def xi_series(s0):
    s = arb_series([s0,1],3)
    return s*(s-1)/2 * (-s*arb.pi().log()/2).exp() * (s/2).gamma() * s.zeta()
c = arb(1)/2
v = xi_series(c)
S = v[2]/v[0]
assert S > 0 and S < arb(23105)/1000000
q = 10**15
readings = [q]
for j in range(1,11):
    y = arb(16*j).sqrt()
    v = xi_series(c+y)
    f = v[1]/(2*y*v[0]*S)
    r = int((q*f+arb(1)/2).floor().unique_fmpz())
    assert (q*f-r).abs_upper() < 1
    readings.append(r)
print(readings)
def diff(k):
    scale=factorial(k)*16**k*q
    d=Q(sum((-1)**j*comb(k,j)*readings[j] for j in range(k+1)),scale)
    return d,Q(2**k-1,scale)
d9,e9=diff(9)
d10,e10=diff(10)
left=Q(141338,10000)**2
right=Q(141432,10000)**2
upperS=Q(23105,10**6)
lhs=upperS*left*prod(left+16*j for j in range(1,11))*(d10+e10)
rhs=(d9+e9)/((right+160)*(d10-e10))
print(float(lhs),float(rhs))
assert d10>e10 and lhs < 1 and rhs < 1

