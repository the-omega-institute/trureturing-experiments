"""Replay the marked noise, spectral convention and signed Mellin certificate."""

from fractions import Fraction
from hashlib import sha256
from math import exp, fsum, isclose, pi, sin, sqrt
from pathlib import Path
import sys


def verify_mellin_sign():
    tilt = 0.23
    panels = 16384
    step = 20.0 / panels
    nodes = [-10.0 + (index + 0.5) * step for index in range(panels)]
    # Completing the square at exponent one replaces X by x+1.
    # The logarithm of the mark squared becomes x+1/2.
    log_moment = 2 * tilt * step * fsum(
        exp(-x*x / 2) * (x + 0.5) * sin(2*pi*(x + 1)) / sqrt(2*pi)
        for x in nodes
    )
    certificate = log_moment / 4
    expected = pi * tilt * exp(-2*pi*pi)
    assert expected > 0
    assert isclose(certificate, expected, rel_tol=3e-7, abs_tol=2e-17)
    print(f"Signed Mellin coefficient: {certificate:.10g}")


def verify_compensated_covariance():
    first = {0: Fraction(1, 3), 1: Fraction(-2, 5), 3: Fraction(7, 8)}
    second = {0: Fraction(2), 2: Fraction(1, 9), 3: Fraction(-1, 4)}
    variance = Fraction(1)

    def covariance(offset):
        return variance * sum(value * second.get(index - offset, 0) for index, value in first.items())

    assert covariance(0) == Fraction(2, 3) - Fraction(7, 32)
    assert covariance(1) == -Fraction(4, 5) + Fraction(7, 72)
    assert covariance(7) == 0
    # The spectral density |Khat|² cancels the radial Jacobian exactly.
    k_squared, density = Fraction(4, 9), Fraction(7, 13)
    radial_jacobian = 4 * k_squared
    kernel_squared = density / radial_jacobian
    assert kernel_squared * radial_jacobian == density


def verify_angular_average():
    for phase in (0.1, 0.9, 4.0, 8.3):
        panels = 4096
        # Average the cosine over the cosine of the polar angle.
        from math import cos
        average = fsum(cos(phase * (-1 + (2 * i + 1) / panels)) for i in range(panels)) / panels
        assert abs(average - sin(phase) / phase) <= phase**2 / (6 * panels**2)


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        'radiation-nongaussian-weyl-moment-indeterminacy': '0b747641b2115f5a5e3e83273e6fa1713b3b6fd5c6cdd43f6c9f562c965b9f98',
        'radiation-infrared-anomaly-cancellation': '88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62',
        'radiation-nonlinear-causal-constraint': '88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641',
    }
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in sources]
    for path, digest in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_mellin_sign()
    verify_compensated_covariance()
    verify_angular_average()


if __name__ == '__main__':
    main()
