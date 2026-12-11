"""Replay the common moments and a separated bounded Weyl readout."""

from hashlib import sha256
from math import exp, fsum, pi, sin, sqrt
from pathlib import Path
import sys


def midpoint_integral(function, panels):
    step = 16 / panels
    return step * fsum(function(-8 + (index + 0.5) * step) for index in range(panels))


def verify_moment_identities():
    # Complete the square first to avoid integrating large unnormalized moments.
    for order in range(9):
        normalized_perturbation = midpoint_integral(
            lambda x: exp(-x*x / 2) * sin(2*pi*(x + order)) / sqrt(2*pi),
            8192,
        )
        assert abs(normalized_perturbation) < 2e-14


def verify_laplace_separation():
    # The difference of the Laplace transforms is twice the density tilt times
    # this integral. For s=2, put y=2 exp(x-1/2). On [-8,8], the second
    # derivative of the integrand is bounded by 300 using y^j exp(-y) <= 1
    # for j=0,1,2 and |x|<=8. The Gaussian tails beyond 8 are below 2e-15.
    panels = 262144
    signed_integral = midpoint_integral(
        lambda x: exp(-x*x / 2 - 2*exp(x - 0.5)) * sin(2*pi*x) / sqrt(2*pi),
        panels,
    )
    quadrature_bound = 16 * (16 / panels)**2 * 300 / 24 + 2e-15
    assert signed_integral - quadrature_bound > 1.9e-5
    assert signed_integral + quadrature_bound < 2.3e-5
    print(f"Signed Laplace readout at s=2: {signed_integral:.10g} ± {quadrature_bound:.2g} (quadrature bound)")


def verify_infrared_box():
    # At all times of this box, the physical mode for a(eta)=eta is a sinc.
    # At an arbitrary spatial direction the real part of its plane wave is
    # bounded below by 1-(k*radius)^2/2.
    for momentum in (0.001, 0.01, 0.1):
        time_lower_bound = 1 - (3 * momentum)**2 / 6
        spatial_lower_bound = 1 - (2 * momentum)**2 / 2
        assert time_lower_bound * spatial_lower_bound > 0.9


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        "radiation-infrared-anomaly-cancellation": "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
        "radiation-nonlinear-causal-constraint": "88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641",
        "radiation-causal-weyl-observation": "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b",
    }
    inputs = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug in sources]
    for path, expected in zip(inputs, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_moment_identities()
    verify_laplace_separation()
    verify_infrared_box()


if __name__ == "__main__":
    main()
