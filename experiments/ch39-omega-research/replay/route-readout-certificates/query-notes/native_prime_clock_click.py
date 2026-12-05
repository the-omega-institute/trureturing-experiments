"""Marginal Bell-click readouts for the native 14,65,910 intervention."""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

from flint import arb, ctx

ctx.prec = 160
table = Path(sys.argv[1]).read_bytes()
assert sha256(table).hexdigest() == "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
signs = list(product((-1, 1), repeat=3))
rotated = [5, 7, 1, 3, 4, 6, 0, 2]
for s, index in zip(signs, rotated):
    x, y, z = s
    assert signs[index] == (-y, z, -x)

expected = {2: (Fraction(4571, 20000), Fraction(5337, 20000)),
            3: (Fraction(4427, 20000), Fraction(67, 250))}
bounds = {2: (-37893821643, -37893821642), 3: (-47049057106, -47049057105)}
for prime in (2, 3):
    scale = 4 * arb(prime).log() / arb.pi()
    direct = split = 0
    for row in table.splitlines()[:10000]:
        ordinate = arb(row.strip().decode(), "0.000000003")
        for signed in (ordinate, -ordinate):
            index = (scale * signed).floor()
            assert index.is_exact()
            original = int(index.unique_fmpz()) % 8
            x, y, _ = signs[original]
            xx, yy, _ = signs[rotated[original]]
            direct += 1 + x * y
            split += 1 + xx * yy
    observed = Fraction(direct, 80000), Fraction(split, 80000)
    assert observed == expected[prime]
    r = 1 / arb(prime).sqrt()
    coefficient = -arb(prime).log() * (r.atan() + (r*r).atan()) / (2 * arb.pi()**2)
    lo, hi = bounds[prime]
    assert coefficient * 10**12 > lo and coefficient * 10**12 < hi
    print("Prime", prime, "direct, split and difference:", *observed, observed[0] - observed[1])
    print("Ordered first-order coefficient:", coefficient)
