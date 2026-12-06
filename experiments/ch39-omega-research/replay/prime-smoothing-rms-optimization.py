"""Constants in the counted-occurrence and coherent zero-spectrum RMS bounds."""
from flint import arb, ctx

ctx.prec = 160
pi = arb.pi()
euler = arb.const_euler()
# Derivative at s=0 of I(s)=pi*2^(-1-s)/(Gamma(2-s)*cos(pi*s/2)).
# I(0)=pi/2, and I'(0)/I(0)=psi(2)-log 2.
I0 = pi/2
log_derivative = arb(2).digamma()-arb(2).log()
assert (log_derivative-(1-euler-arb(2).log())).contains(0)
D0 = I0*(log_derivative-(2*pi).log())/pi
assert arb('-1.05412') < D0 < arb('-1.054119')
# Restricted Montgomery triangular test, normalized to unit diagonal.
# sigma↑1 gives 4/3, so the coherent optimized leading coefficient
# is bounded above by (4/3) times the counted-occurrence value 1/2.
for sigma in (arb('.9'), arb('.99'), arb('.999')):
    constant = 1/sigma+sigma/3
    assert constant > arb(4)/3
print('Counted-occurrence optimized leading energy:', arb(1)/2)
print('Counted-occurrence optimized second coefficient:', D0)
print('Coherent RH-only leading energy bracket:', arb(1)/2, arb(2)/3)
