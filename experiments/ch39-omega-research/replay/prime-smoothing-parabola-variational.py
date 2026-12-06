"""Strictly improve the parabolic norm with an explicit quartic admixture."""
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 128
pi = arb.pi()
c = arb(1)/30
# A positive root of the mixed transform is the unique crossing of tan x
# and x*B/A on the n-th positive tangent branch; these derivative bounds
# prove uniqueness for n>=1. Initially B/A=1+5*c*x^2/A and tan x>x+x^3/3.
assert (1-c)/(1-6*c)+(arb(5)/2)*c/(1-6*c) < 2
assert 1+pi*pi > 2


def root(n, mixed):
    lower, upper = Fraction(0), Fraction(1, 2)
    for _ in range(60):
        midpoint = (lower+upper)/2
        y = arb(str(midpoint))*pi
        x = arb(n)*pi+y
        if mixed:
            A = (1-6*c)*x*x+15*c
            B = (1-c)*x*x+15*c
            value = A*y.sin()-x*B*y.cos()
        else:
            value = y.sin()-x*y.cos()
        if value > 0:
            upper = midpoint
        else:
            assert value < 0
            lower = midpoint
    return pi*(arb(n)+arb(str(lower)).union(arb(str(upper))))


def mixed_primitive(x):
    sine, cosine, si = x.sin(), x.cos(), x.si()
    parabolic = 3*(si+cosine/x-sine/x**2)/2
    quartic = 15*(si+cosine/x+sine/x**2+6*cosine/x**3-6*sine/x**4)/8
    return (1-c)*parabolic+c*quartic


previous = arb(0)
parabolic_previous = arb(0)
absolute_upper = arb(0)
parabolic_lower = arb(0)
for n in range(1, 16385):
    x = root(n, True)
    primitive = mixed_primitive(x)
    absolute_upper += (primitive-previous).abs_upper()
    previous = primitive
    x_parabolic = root(n, False)
    primitive_parabolic = 3*x_parabolic.si()/2
    parabolic_lower += (primitive_parabolic-parabolic_previous).abs_lower()
    parabolic_previous = primitive_parabolic
R = x.lower()
# Integrate the elementary pointwise bounds for the two transforms.
tail = (1-c)*(3/R+arb('1.5')/R**2)+c*(arb('7.5')/R**2+15/R**3+arb('11.25')/R**4)
# Smooth with a nonnegative bump after compression by .999999.
mixed_upper = (absolute_upper+tail)/(pi*arb('.999999'))
parabola_lower = parabolic_lower/pi
assert mixed_upper < arb('.924344') < arb('.924394') < parabola_lower
print('Smooth mixed-window upper bound:', mixed_upper)
print('Parabolic-window lower bound:', parabola_lower)
