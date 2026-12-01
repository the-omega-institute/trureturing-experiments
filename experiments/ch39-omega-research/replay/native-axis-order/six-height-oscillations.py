"""A finite product-kernel certificate for both signs of the primitive height fluctuations."""

from itertools import product
from flint import acb, acb_series, arb, ctx, dirichlet_char

ctx.prec, ctx.cap = 160, 2
zeros = acb.zeta_zeros(1, 6)
character = dirichlet_char(4, 3)
amplitude = arb(0)
class_amplitude = arb(0)
for rho in zeros:
    point = rho / 2
    derivative = acb_series([rho, 1], prec=2).zeta()[1]
    assert abs(derivative) > 0
    value = point.zeta() * point.dirichlet_l(character)
    value /= point * 2 * derivative * (1 + acb(2)**(-point))
    amplitude += abs(value)
    for prime in (5, 13):
        x = acb(prime)**(-point)
        value *= (1-x)/(1+x)
    class_amplitude += abs(value)
assert arb("0.36611966299") < amplitude < arb("0.36611966301")
assert arb("0.21192665827") < class_amplitude < arb("0.21192665829")
checked = 0
for signs in product((-1, 0, 1), repeat=6):
    support = [s for s in signs if s]
    if len(support) < 2 or support[0] < 0:
        continue
    height = sum((s*rho.imag for s, rho in zip(signs, zeros)), arb(0))
    assert abs(height) > arb("0.0807")
    assert abs(acb(arb(1)/2, height).zeta()) > arb("0.0122")
    checked += 1
assert checked == 358
print(checked, amplitude, class_amplitude)
