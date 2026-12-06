"""Exact upper envelope, regular-center lower witnesses and large-buffer equality."""

from fractions import Fraction
from flint import arb, ctx

ctx.prec = 160
pi = arb.pi()
chi = 1-2*arb(-2).exp()
b = chi.acos()
T = ((1+chi)/(1-chi)).sqrt()
lo, hi = Fraction('.376'), Fraction('.377')


def cubic(value):
    return 2*value**3+value**2+2*value-1


assert cubic(lo) < 0 < cubic(hi)
for _ in range(120):
    midpoint = (lo+hi)/2
    if cubic(midpoint) < 0:
        lo = midpoint
    else:
        hi = midpoint
rho = 4*(pi/8-arb(str(lo)).union(arb(str(hi))).atan())


def K(m, S):
    """Exact one-read optimum for known opposite-side strips."""
    return (((b+S+m)/2).sin()/((b+S-m)/2).sin()).log()/2


def H(S):
    """Largest log half-range at a nearest positive center."""
    return ((pi/8).tan()*(S/2).tan()).atanh()


def universal_upper(m):
    M = rho-m
    t, v, u = (pi/8).tan(), 1/T, (m/2).tan()
    B = v*(t+u)
    x = 2*u/(B+(B*B+4*t*u).sqrt())
    assert x > 0
    assert (t*x*x+B*x-u).contains(0)
    S = (2*x.atan()).min(M)
    return K(m, S)


def reference_gaps(M, gamma):
    amplitude = chi/(gamma-M).cos()
    assert 0 < M < gamma < pi/4-M and amplitude < 1
    adjacent = ((1+amplitude*(gamma+M).cos())/(1+amplitude*(gamma+M).sin())).log()/4
    central = (chi*(gamma-M).tan()).atanh()/2
    return amplitude, adjacent, central


def first_center_gap(amplitude, gamma, S):
    return ((amplitude*gamma.sin()*S.sin())/(1+amplitude*gamma.cos()*S.cos())).atanh()/2


# The general upper envelope's unique crossing with the two-strip radius
# separates the exact large-buffer regime from the smaller-buffer problem.
for value, sign in [('0.01058651', 1), ('0.01058653', -1)]:
    m = 2*arb(value)
    assert sign*(H(rho-m)-K(m, rho-m)) > 0

# A uniform first reference proves large-buffer attainment whenever H(M)<=K.
gamma = arb('.274')
mmax = rho/2
assert rho < gamma < pi/4-rho
amplitude, adjacent, central = reference_gaps(mmax, gamma)
assert adjacent-K(mmax, mmax) > arb('.001456')
assert central-K(mmax, mmax) > arb('.001489')
assert amplitude < arb('.77') and amplitude*(gamma-mmax).tan() < arb('.22')
assert (arb('.22')+2*arb('.77'))/4 < arb('.5')
xmax = chi*(gamma-mmax).tan()
assert chi/(2*(gamma-mmax).cos()**2*(1-xmax*xmax)) < arb('.5')
assert 1/(2*((b+rho)/2).tan()) > 1
print('Large-buffer exact axial two-read supremum: K(m,M).')
print('Crossover epsilon in [0.01058651, 0.01058653].')

# For each sample delta, a specified regular reference separates all four
# centers. If needed, the certified retained radius S bounds the shorter
# side because H_gamma(S)>delta. The known-center last read then succeeds.
rows = [
    ('0.0001', '2.521579', '0.652338550428', '0.001648358407', '2.52317'),
    ('0.001', '2.468129', '0.642212237911', '0.016448188729', '2.48402'),
    ('0.003', '2.356989', '0.621226438331', '0.049061460327', '2.40446'),
    ('0.005', '2.255539', '0.602161473163', '0.081206573031', '2.33350'),
    ('0.008', '2.154039', '0.575173242769', None, '2.23984'),
    ('0.01', '2.165519', '0.554387156686', None, '2.18431'),
]
for epsilon, lower, angle, radius, upper in rows:
    eps = arb(epsilon)
    m, M = 2*eps, rho-2*eps
    delta = arb(lower)*eps
    gamma = arb(angle)
    amplitude, adjacent, central = reference_gaps(M, gamma)
    assert adjacent > delta and central > delta
    if radius is None:
        S = M
    else:
        S = arb(radius)
        assert m < S < M and first_center_gap(amplitude, gamma, S) > delta
    assert K(m, S) > delta
    assert universal_upper(m)/eps < arb(upper)
    print(f'epsilon={epsilon}: normalized axial supremum in ({lower}, {upper})')
