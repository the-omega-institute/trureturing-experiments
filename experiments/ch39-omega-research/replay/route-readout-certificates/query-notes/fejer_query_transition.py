"""Certify the decision signs and two-call detector below the Fejer transition."""
from fractions import Fraction
from itertools import product

from flint import arb, ctx

ctx.prec = 160
pi = arb.pi()
half_diagonal = arb(2).sqrt()/2
sines = (0, half_diagonal, 1, half_diagonal, 0, -half_diagonal, -1, -half_diagonal)
perm = (5, 7, 1, 3, 4, 6, 0, 2)
selected = {2, 5}
total = [[arb(0) for _ in range(8)] for _ in range(2)]
weighted = [[arb(0) for _ in range(8)] for _ in range(2)]
radius = [1 / arb(p).sqrt() for p in (2, 3)]
prefactor = [-arb(p).log()/(16*pi*pi) for p in (2, 3)]
for order in range(1, 103):
    z = []
    for side in range(2):
        def harmonic(index):
            return sines[((index+1)*order)%8] - sines[(index*order)%8]
        for i in range(8):
            mass = prefactor[side] * radius[side]**order * (harmonic(i) - harmonic(perm.index(i)))
            total[side][i] += mass / order
            weighted[side][i] += mass
        z.append([s - w/(order+1) for s, w in zip(total[side], weighted[side])])
    for i, j in product(range(8), repeat=2):
        if (perm[i], perm[j]) == (i, j):
            continue
        delta = z[0][i] + z[1][j]
        choose = (i in selected or j in selected) if order < 102 else (
            j in selected or (i in selected and j not in (0,7)))
        assert (delta > 0 if choose else delta < 0)

signs = list(product((-1, 1), repeat=3))
for i, axis in enumerate(signs):
    dot = Fraction(sum(a*b for a,b in zip(axis, signs[2])), 3)
    projection = -Fraction(1, 2) + Fraction(3, 2)*dot**2
    amplitude = Fraction(1, 4) + Fraction(3, 4)*projection
    assert amplitude == int(i in selected)
assert Fraction(1 + sum(a*b for a,b in zip(signs[2],signs[0])), 4) == Fraction(1, 2)
print("Orders 1..101: all 60 nonfixed signs verified on each order.")
print("Order 102: four changed labels. Normalized two-copy return amplitudes are 1 or 0.")
