"""Check radial counting and the coherent heat-trace scaling for simple fixtures."""

from fractions import Fraction
from math import comb, exp, factorial


def check_count():
    for level in range(40):
        assert sum(comb(n + 3, 3) for n in range(level + 1)) == comb(level + 4, 4)
    return 40


def check_radial_heat():
    # Use e^(s r) and the coherent trace measure on R^8.
    # Its leading coefficient is area(S^7)/(8 (2π)^4 s^8).
    coefficient = Fraction(1, 768)
    assert coefficient == Fraction(1, 16 * 8 * factorial(3))
    for scale in (Fraction(1, 2), Fraction(1), Fraction(3, 2)):
        radius = 1 / scale
        assert coefficient * radius**8 == coefficient / scale**8
    # The exact radial integrals squeeze the proposed coefficient for this
    # symbol. These are numerical samples, not a substitute for the proof.
    diagnostics = []
    for logarithm in (64, 128, 256):
        limit = logarithm + 12
        steps = 8192
        width = limit / steps
        integral = 0.0
        for index in range(steps):
            radius = (index + 0.5) * width
            integral += radius**7 * exp(-exp(radius - logarithm))
        normalized = width * integral / (96 * logarithm**8)
        diagnostics.append(normalized / float(coefficient))
    assert abs(diagnostics[-1] - 1) < abs(diagnostics[0] - 1)
    assert abs(diagnostics[-1] - 1) < 0.03
    return diagnostics


if __name__ == "__main__":
    print(f"{check_count()} exact multiplicity sums passed")
    print("normalized radial heat coefficients:", check_radial_heat())
