"""Certify constants for the unrestricted logarithmic Hopf observation limit."""

from fractions import Fraction
from flint import arb, ctx

ctx.prec = 160
chi = 1-2*arb(-2).exp()
lo, hi = Fraction('.376'), Fraction('.377')
for _ in range(120):
    midpoint = (lo+hi)/2
    if 2*midpoint**3+midpoint**2+2*midpoint-1 < 0:
        lo = midpoint
    else:
        hi = midpoint
rho = 4*(arb.pi()/8-arb(str(lo)).union(arb(str(hi))).atan())
cutoff_angle = (-chi).acos()
ratio = ((1+chi)/(1-chi)).sqrt()
assert cutoff_angle-rho > arb.pi()-cutoff_angle
assert arb.pi()/4-2*rho > rho
assert arb.pi()/2-rho > rho
assert cutoff_angle/2 > rho/2
# For an isolated known pair of opposite strips, the attaining in-plane
# reference has a negative center component and increasing projection.
beta = chi.acos()
assert beta > 0
assert beta+2*rho < arb.pi()
assert beta+rho < arb.pi()/2
assert rho.cos() > chi
assert (beta+rho/2).cos() < (rho/2).cos()
print('Unrestricted limiting logarithmic error divided by epsilon:', ratio)
print('Single known-center tangent-strip limiting coefficient:', 1/((beta+rho)/2).tan())
