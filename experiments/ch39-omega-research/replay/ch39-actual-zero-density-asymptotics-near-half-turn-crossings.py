#!/usr/bin/env python3
"""Replay the fixed-scale source checks and certify the local model constants."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
RIGIDITY = "ch39-fixed-energy-half-turn-rigidity-all-smooth-phases"
ADJACENT = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
HAAR = "ch39-actual-zero-native-gauge-threshold-resonance-density.md"
SOURCES = {
    f"{RIGIDITY}.md": "e5ce351d26ae8d993becf51f11bc91b24b140724d7dfcf28290a762cfc18d676",
    f"{RIGIDITY}.py": "62c645a1e9e0af8d948dc9c16609085b960e1ec0a40699e465fd913f907c4a1f",
    f"{ADJACENT}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{ADJACENT}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    HAAR: "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
}


def check_group_coefficients(source):
    fields = source["FIELDS"]
    weights = [source["dirac_weights"](charge, color, weak)
               for _, charge, color, weak in fields]
    odd = tuple(a + b for a, b in zip(weights[0], weights[3], strict=True))
    residual = (odd[2] - odd[0], odd[2] - odd[1])
    assert residual == (Fraction(4, 5), -Fraction(4, 3))
    assert max(abs(residual[0]), abs(residual[1]),
               abs(residual[0] - residual[1])) == Fraction(32, 15)
    projector = source["UNIVERSAL_PROJECTOR"]
    assert projector == (5, 3, -8) and sum(projector) == 0
    dot = source["dot"]
    assert dot(projector[:2], residual) == 0
    projected = tuple(dot(projector, vector) for vector in weights)
    assert projected == (-4, 0, -4, 4, 4)
    odd_spread = sum(charge**2 * (max(vector) - min(vector))
                     for (_, charge, _, _), vector in zip(fields, weights, strict=True)
                     if charge % 2)
    even_spread = sum(charge**2 * (max(vector) - min(vector))
                      for (_, charge, _, _), vector in zip(fields, weights, strict=True)
                      if charge % 2 == 0)
    assert (odd_spread, even_spread) == (Fraction(118, 15), Fraction(728, 15))
    print("2*pi*v = (4/5, -4/3), spread(2*pi*v) = 32/15, (5,3).v = 0")
    print("charge-squared spread sums: odd 118/15, even 728/15")

    odd_cap = arb(2) / arb("9e-8") + 2100 + arb("1e-18")
    assert odd_cap < arb("2.23e7")
    variation = (arb("2.23e7") * arb(str(odd_spread))
                 + arb("1e-18") * arb(str(even_spread))) / arb.pi()
    assert variation < 56_000_000
    assert 6_000_000 / arb.pi() > arb(1_900_000)
    assert 2 / arb(230_000).sqrt() < arb("0.004171")
    print("spread variation coefficient < 56000000; projected coefficient >= 6000000/pi")
    print("Haar upper bound coefficient 2/sqrt(230000) < 0.004171")


def strip_integral(order, coefficient, partitions):
    """Bound the integral of sqrt(1 - coefficient*z**order/8) over [0,1]."""
    values = [(1 - arb(coefficient) * (arb(k) / partitions)**order / 8).sqrt()
              for k in range(partitions + 1)]
    return sum(values[1:]) / partitions, sum(values[:-1]) / partitions


def check_local_model():
    # For (3*x**m + y**2, -5*x**m + y**2), the spread constraint gives
    # |x**m| < 1/8 and then 0 <= y**2 < 1 - c*|x**m|.
    # The positive branch uses c=3. The negative branch uses c=5.
    assert 5 * Fraction(1, 8) < 1
    assert 5 * 3 + 3 * -5 == 0 and 5 + 3 == 8
    expected = {
        1: ("0.43025", "0.43030"),
        2: ("1.31999", "1.32007"),
        3: ("1.86277", "1.86292"),
    }
    one = arb(1)
    for order, (expected_lower, expected_upper) in expected.items():
        positive_lower, positive_upper = strip_integral(order, 3, 4096)
        other_coefficient = 5 if order % 2 else 3
        other_lower, other_upper = strip_integral(order, other_coefficient, 4096)
        factor = 2 * (one / 8)**(one / order)
        lower = factor * (positive_lower + other_lower)
        upper = factor * (positive_upper + other_upper)
        assert arb(expected_lower) < lower < upper < arb(expected_upper), (
            order, lower, upper)
        if order == 1:
            exact = sum(arb(4) / (3 * coefficient)
                        * (1 - (1 - arb(coefficient) / 8)**(arb(3) / 2))
                        for coefficient in (3, 5))
            assert lower < exact < upper
        exponent = Fraction(1, 2) + Fraction(1, order)
        print(f"local model m={order}: exponent {exponent}, "
              f"unit sublevel area in ({expected_lower}, {expected_upper})")


def main():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    run_path(str(HERE / f"{ADJACENT}.py"))["main"]()
    rigidity = run_path(str(HERE / f"{RIGIDITY}.py"))
    rigidity["main"]()
    mass = run_path(str(HERE / f'{rigidity["MASS"]}.py'))
    source = run_path(str(HERE / f'{mass["MOVING"]}.py'))
    ctx.prec, ctx.threads = 256, 1
    check_group_coefficients(source)
    check_local_model()


if __name__ == "__main__":
    main()
