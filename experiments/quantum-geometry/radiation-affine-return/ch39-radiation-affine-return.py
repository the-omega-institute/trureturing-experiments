"""Replay the affine phase and third derivative of the radiation trace tail."""

from fractions import Fraction
from hashlib import sha256
import cmath
import math
from pathlib import Path
import sys


def verify_translated_tail():
    gamma = Fraction(1, 360)
    for time, shift in ((2, 1), (9, -2), (14, 3)):
        time, shift = Fraction(time), Fraction(shift)
        for epsilon in (0.001, 0.0001):
            # Integral of k⁴ exp[(2i(t+d)-epsilon)k] after differentiating k e^{2ik(t+d)}.
            observed = (4 * float(gamma) * (2j)**3 * math.factorial(4)
                        / (epsilon - 2j * float(time + shift))**5).real
            expected = 24 * gamma / (time + shift)**5
            assert math.isclose(observed, float(expected), rel_tol=1e-6)


def verify_compact_moments():
    points, weights = (Fraction(-1), Fraction(0), Fraction(2)), (2, -3, 1)
    for time in map(Fraction, (5, 8, 15)):
        exact = sum(weight / (2 * time - point)**5
                    for point, weight in zip(points, weights, strict=True))
        series = sum(
            math.comb(order + 4, 4) * sum(weight * point**order
                                         for point, weight in zip(points, weights, strict=True))
            / (2 * time)**(order + 5) for order in range(20)
        )
        assert abs(series - exact) < Fraction(1, 10**12)
    assert sum(weights) == 0
    assert sum(point * weight for point, weight in zip(points, weights, strict=True)) == 0
    assert sum(point**2 * weight for point, weight in zip(points, weights, strict=True)) == 6


def verify_cross_and_phase():
    for time in (0.1, 1, 8, 1000):
        # An Abel-smoothed cross term with fBC=exp(-k) equals atan(2t).
        value = ((1 - 2j * time)**-1)
        from_integral = -cmath.log(1 - 2j * time).imag
        assert 0 < from_integral < math.pi / 2
        assert math.isclose(from_integral, math.atan(2 * time))
        assert abs(value) <= 1
    for shift in (-2.0, 0.3, 1.75):
        for index in (10, 100, 1000):
            first = math.pi * index / abs(shift)
            second = first + math.pi / (2 * abs(shift))
            assert abs(cmath.exp(2j * shift * first) - 1) < 2e-12
            assert abs(cmath.exp(2j * shift * second) + 1) < 2e-12


def main():
    root = Path(__file__).resolve().parent.parent
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else (
        root / "radiation-infrared-finite-return" / "README.md"
    )
    assert sha256(source.read_bytes()).hexdigest() == "5ad6449e6b903eeb201cee74f9916a2ce7c20a2db9f14c5cdaff0ba6b3ff65f5"
    verify_translated_tail()
    verify_compact_moments()
    verify_cross_and_phase()
    print("Affine clock phase, translated finite part and compact-moment fixtures passed")


if __name__ == "__main__":
    main()
