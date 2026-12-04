"""Certify the eighth and tenth angular modes and the optimal erasure bound.

Install python-flint 0.9.0 and pass the pinned ch39-arc-relative-determinant.py
from trureturing-experiments as the only argument.
"""
from itertools import combinations, product
from pathlib import Path
import runpy
import sys

from flint import acb, acb_mat, arb, ctx

shell = runpy.run_path(str(Path(sys.argv[1]).resolve()))
ctx.prec = 128
inner = [6, 7, 8]
outer = [i for i in range(19) if i not in inner]


def block(matrix, rows, columns):
    return acb_mat([[matrix[i, j] for j in columns] for i in rows])


def precision(a, b):
    return shell['matrix'](0, {724: acb(a), 804: acb(b)})


zero = precision(0, 0)
fixed = block(zero, outer, inner)
colors = [fixed, block(precision(1, 0), outer, inner) - fixed,
          block(precision(0, 1), outer, inner) - fixed]
outer_block = block(zero, outer, outer)
for size in range(1, len(outer) + 1):
    leading = range(size)
    determinant = block(outer_block, leading, leading).det()
    assert determinant.imag.contains(0) and determinant.real > 0
outer_inverse = outer_block.inv()
terms = {(i, j): left.conjugate().transpose() * outer_inverse * right
         for (i, left), (j, right) in product(enumerate(colors), repeat=2)}
fixed_inner = block(zero, inner, inner) - sum(
    (terms[i, i] for i in range(3)), acb_mat(3, 3))
pairs = list(combinations(range(3), 2))
coefficients = [terms[i, j] + terms[j, i] for i, j in pairs]
minimum_pivot = fixed_inner[2, 2].real - sum(abs(m[2, 2].real) for m in coefficients)
maximum_coupling = abs(fixed_inner[0, 1]) + sum(abs(m[0, 1]) for m in coefficients)
assert minimum_pivot > 6 and minimum_pivot - 2*maximum_coupling > arb('0.53')


def two_ends(theta, phi):
    # The reduced three-site block is even under (theta, phi) -> (-theta,-phi)
    # by the odd coordinate permutation and its cyclic symmetry.
    cosines = (theta.cos(), phi.cos(), (phi - theta).cos())
    pivot, directed = [fixed_inner[a, b] - sum(
        factor * coefficient[a, b] for factor, coefficient in zip(cosines, coefficients))
        for a, b in ((2, 2), (0, 1))]
    assert pivot.imag.contains(0)
    pivot = pivot.real
    if not pivot > 0:
        return None
    # The three-site block is Hermitian circulant in the ordered inner cycle.
    return pivot - abs(directed)**2 / pivot, directed.conjugate()**2 / pivot - directed


def signs(hopping, ref):
    relative = hopping / ref
    size = abs(relative)
    if not size > 0:
        return False
    unit = relative / size
    return (all((unit**k).real > arb('0.10') for k in (2, 4, 6))
            and (unit**8).real < -arb('0.03'))


pi = arb.pi()
ref = two_ends(arb(0), arb(0))[1]
point_diagonal, point_hopping = two_ends(pi, pi)
assert point_diagonal - abs(point_hopping) < arb('4.29766')
assert signs(point_hopping, ref)
cutoff = arb('4.300')
side = 16
pending = [(i, j, side) for i, j in product(range(side), repeat=2)]
visited = 0
certified_leaves = 0
max_side = side
while pending:
    i, j, side = pending.pop()
    visited += 1
    max_side = max(side, max_side)
    half_width = pi / side
    midpoint = ((2*i + 1 - side) * half_width, (2*j + 1 - side) * half_width)
    reduced = two_ends(*(x + arb(0, half_width) for x in midpoint))
    if reduced is not None:
        diagonal, hopping = reduced
        if diagonal - abs(hopping) > cutoff or signs(hopping, ref):
            certified_leaves += 1
            continue
    assert side < 32768
    pending.extend((2*i + a, 2*j + b, 2*side) for a, b in product(range(2), repeat=2))

print('Two-endpoint energy at (pi, pi):', (point_diagonal - abs(point_hopping)).str(16))
print('Relative angular factors at (pi, pi):',
      *((((point_hopping / ref) / abs(point_hopping / ref))**k).real.str(12)
        for k in (2, 4, 6, 8)))
print('Lower bound on the third-station elimination pivot:', minimum_pivot.str(12))
assert (visited, certified_leaves, max_side) == (9160, 6934, 1024)
print('Whole torus certificate:', visited, 'boxes visited,', certified_leaves,
      'certified leaf boxes, maximum grid denominator', max_side)
print('If D-|C| <= 4.300, cos(2 phi), cos(4 phi), cos(6 phi) > 0.10 and cos(8 phi) < -0.03.')

# A small box with an energy gap below the whole-torus cutoff supplies a
# quantitative contribution. The full Gaussian weight is proportional to d^-2.
radius = arb('0.002')
near_pi = pi + arb(0, radius)
low_diagonal, low_hopping = two_ends(near_pi, near_pi)
low_energy = arb('4.298')
assert low_diagonal - abs(low_hopping) < low_energy
assert arb('1.2') < abs(low_hopping) < arb('1.3')
assert signs(low_hopping, ref)
assert zero[8, 8].real == 8
square_radius = 16384
mass = radius**2 / pi**2
x_lower = 2 * arb('1.2') * square_radius
x_upper = 2 * arb('1.3') * square_radius
# I_k(x) >= exp(x)/(24 sqrt(x)) for 0 <= k <= 8 and x >= 512.
# The first term comes from t <= x^-1/2, the second bounds all negative lobes.
bessel_gap = 1 - (pi / 16).cos()
assert x_lower > 512 and 512 * bessel_gap > arb('0.5')
assert 8 / arb(512).sqrt() < pi / 3
assert arb(512).sqrt() * (-512 * bessel_gap).exp() < (-arb('0.5')).exp() / (2*pi) - arb(1)/24

# Compare opposite-sign upper and aligned-sign lower bounds
# after dividing both contributions by exp(-2 * low_energy * square_radius).
minimum_weight = arb(1)/64
maximum_weight = arb(1)/36
minimum_sign = arb('0.03')
aligned = mass * minimum_weight * minimum_sign / (24 * x_upper.sqrt())
opposed = maximum_weight * (-2 * (cutoff - low_energy) * square_radius).exp()
assert opposed < aligned
print('Normalized aligned-sign lower bound:', aligned.str(12))
print('Normalized opposite-sign upper bound:', opposed.str(12))
print('Signed ring tests at |z|=|w|=128: modes 2, 4, 6 positive; mode 8 negative.')


cutoff = arb("4.300")
mode = 10

def tenth_factor(hopping):
    relative = hopping / ref
    magnitude = abs(relative)
    if magnitude > 0:
        return ((relative / magnitude)**mode).real
    return arb(0, 1)


side = 16
pending = [(i, j, side) for i, j in product(range(side), repeat=2)]
leaf_count = 0
while pending:
    i, j, side = pending.pop()
    half_width = pi / side
    center = ((2*i + 1 - side) * half_width, (2*j + 1 - side) * half_width)
    reduced = two_ends(*(angle + arb(0, half_width) for angle in center))
    if reduced is not None:
        diagonal, hopping = reduced
        if diagonal - abs(hopping) > cutoff or tenth_factor(hopping) < -arb('0.4'):
            leaf_count += 1
            continue
    assert side < 32768
    pending.extend((2*i + a, 2*j + b, 2*side) for a, b in product(range(2), repeat=2))

radius = arb('0.002')
near_pi = pi + arb(0, radius)
diagonal, hopping = two_ends(near_pi, near_pi)
low_energy = arb('4.298')
assert diagonal - abs(hopping) < low_energy
assert tenth_factor(hopping) < -arb('0.4')
assert arb('1.2') < abs(hopping) < arb('1.3')
squared_radius = 128**2
bessel_start = arb(1024)
gap = 1 - (pi/(2*mode)).cos()
assert 2 * arb('1.2') * squared_radius > bessel_start
assert bessel_start * gap > arb('0.5') and mode / bessel_start.sqrt() < pi/3
assert bessel_start.sqrt() * (-bessel_start * gap).exp() < (-arb('0.5')).exp()/(2*pi) - arb(1)/24
x_max = 2 * arb('1.3') * squared_radius
negative = (radius/pi)**2 * arb('0.4') / (64 * 24 * x_max.sqrt())
positive = (-2 * (cutoff-low_energy) * squared_radius).exp() / 36
assert negative > positive
print('Tenth mode negative at radius 128:', leaf_count, 'certified leaf boxes')
print('Normalized negative lower and positive upper bounds:', negative.str(12), positive.str(12))

# For u = cos(2 theta), the dual polynomial is
# A + B T_4(u) + D T_5(u) - u = (1-u)(u-t)^2 (U u^2 + V u + W).
h = (pi/9).cos()
t = (2*pi/9).cos()
s = (1-t)/(1+h)
a = 1-s
b = (2*h+5*s)/9
d = s-b
u = -16*d
v = (1+2*t)*u-8*b
w = (a+b)/t**2
discriminant = v**2-4*u*w
assert u > 0 and discriminant < -arb('2.89')
assert arb('0.77331840309') < a**2 < arb('0.77331840310')
print('Dual quadratic discriminant:', discriminant.str(15))
print('Sharp retained quadratic factor:', (a**2).str(15))
print('Sharp lost fraction:', (1-a**2).str(15))
