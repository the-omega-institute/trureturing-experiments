"""Replay the reflection coefficient and the optimal six-shot total variation."""

from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path
import sys


def verify(replay):
    from flint import arb, ctx

    base = Path(__file__).resolve().parent
    frame = run_path(str(base / "six-native-order-response.py"))
    seed = tuple(Fraction(i, 5) for i in (2, 1, 4, 2))
    mirrored = (*seed[:3], -seed[3])
    units = frame["H"]
    orbit = {frame["mul"](frame["mul"](left, seed), frame["conjugate"](right))
             for left, right in product(units, repeat=2)}
    assert len(orbit) == 288
    def moment(q):
        return sum(sum(a*b for a, b in zip(u, q, strict=True))**12
                   for u in orbit) / len(orbit)
    coefficient = (moment(seed) - moment(mirrored)) / frame["disc"](seed)**2
    assert coefficient == Fraction(1155, 16)
    w, x, y, z = seed
    coordinates = tuple(a*a / 2 for a in (w+x, w-x, y+z, y-z))
    assert frame["disc"](seed) == 4*prod(a-b for a, b in combinations(coordinates, 2))
    b, c, d = -12, 36, -24
    cubic_discriminant = b*b*c*c - 4*c**3 - 4*b**3*d - 27*d*d + 18*b*c*d
    assert cubic_discriminant == 72**2
    max_disc = Fraction(4*24*72, 12**6)
    assert max_disc == Fraction(1, 432)
    clock = run_path(str(base / "six-native-order-xi.py"))
    example_gap = clock["verify"](replay)
    seed_disc = frame["disc"](seed)
    optimal_gap = abs(example_gap) * max_disc.numerator * seed_disc.denominator
    optimal_gap /= max_disc.denominator * abs(seed_disc.numerator)
    tv = 32 * optimal_gap
    assert arb("0.00001850088309121661189897464") < tv < arb("0.00001850088309121661189897465")
    print("kernel coefficient", coefficient, "maximum absolute discriminant", max_disc)
    print("full-spectrum optimal full-word total variation", tv)


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
