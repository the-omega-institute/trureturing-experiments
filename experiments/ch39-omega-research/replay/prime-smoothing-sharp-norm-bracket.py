"""Certify a dual lower bound and a smoothed-parabola upper bound for A_g."""

from fractions import Fraction
from pathlib import Path
import json
from flint import arb, ctx

ctx.prec = 128
pi = arb.pi()

# The even dual step function is sum c_j 1_{[-r_j,r_j]}, with
# r_j=1+j/40 and exact millionth coefficients from the attached witness.
data = json.loads(Path(__file__).with_name('prime-smoothing-sharp-norm-dual.json').read_text())
coefficients = data['coefficients']
assert len(coefficients) == 361 and sum(coefficients) == 10**6
assert data['step'] == .025 and data['radius'] == 10
radii = tuple(arb(40+j)/40 for j in range(len(coefficients)))
c = tuple(arb(n)/10**6 for n in coefficients)
remaining = 10**6
moment = arb(2)/3
for j in range(1, len(c)):
    remaining -= coefficients[j-1]
    moment += 2*arb(abs(remaining))/10**6*(radii[j]**3-radii[j-1]**3)/3
assert remaining == coefficients[-1]
assert moment < arb('55.719')
# Linear interpolation error is bounded by moment*h^2/8.
step_denominator = 200
h = arb(1)/step_denominator
end = 265
maximum = abs(2*sum(weight*radius for weight, radius in zip(c, radii))).upper()
for index in range(1, end*step_denominator+1):
    u = arb(index)/step_denominator
    value = 2*sum(weight*(radius*u).sin() for weight, radius in zip(c, radii))/u
    maximum = max(maximum, value.abs_upper())
compact_bound = maximum+moment*h*h/8
tail_bound = 2*sum(abs(weight) for weight in c)/end
bound = max(compact_bound, tail_bound)
assert bound < arb('1.098375') and 1/bound > arb('.9104359')
print('Certified dual Fourier sup bound:', bound)
print('Universal lower bound for A_g:', 1/bound)

# The normalized parabolic window has transform
# 3(sin x-x cos x)/x^3 and primitive
# (3/2)(Si(x)+cos(x)/x-sin(x)/x^2). At each positive zero of
# sin x-x cos x the rational trigonometric terms cancel.
previous = arb(0)
absolute_integral = arb(0)
for n in range(1, 4097):
    lower, upper = Fraction(0), Fraction(1, 2)
    # The unique root is x=(n+t)pi with 0<t<1/2. The rescaled
    # numerator sin(t pi)-(n+t) pi cos(t pi) is strictly increasing.
    for _ in range(78):
        midpoint = (lower+upper)/2
        y = arb(str(midpoint))*pi
        value = y.sin()-(arb(n)*pi+y)*y.cos()
        if value > 0:
            upper = midpoint
        else:
            assert value < 0
            lower = midpoint
    x = pi*(arb(n)+arb(str(lower)).union(arb(str(upper))))
    primitive = 3*x.si()/2
    absolute_integral += (primitive-previous).abs_upper()
    previous = primitive
R = x.lower()
tail = 3/R+arb('1.5')/R**2
# Compress by a=.99999 and convolve a nonnegative unit-mass C_c^2 bump
# supported on the remaining radius. Its Fourier modulus is <=1.
a = arb('.99999')
upper_bound = (absolute_integral+tail)/(pi*a)
assert upper_bound < arb('.9245')
print('Constructive upper bound for A_g:', upper_bound)
