"""Replay the phase, integrated residual, and Wick edge log rate."""

from fractions import Fraction
from hashlib import sha256
from math import exp, isclose, log, sqrt
from pathlib import Path
import sys


def verify_minimizer():
    for source, profile in ((1.0, 4.0), (3.0, 0.5), (0.2, 5.0)):
        weights = (source, source, profile)
        sum_roots = sum(sqrt(weight) for weight in weights)
        optimum = [sqrt(weight) / sum_roots for weight in weights]
        minimum = sum_roots**2
        assert isclose(sum(optimum), 1)
        assert isclose(sum(weight / part for weight, part in zip(weights, optimum, strict=True)), minimum)
        for i in range(1, 29):
            for j in range(1, 30 - i):
                x, y = i / 30, j / 30
                assert source / x + source / y + profile / (1 - x - y) >= minimum - 1e-12


def verify_integrated_residual():
    # Let the elapsed interval be [0, end], Q(s)=3+s, and F(s)=s².
    end = Fraction(7, 5)

    def integrate_cubic(polynomial):
        return end * (polynomial(0) + 4 * polynomial(end / 2) + polynomial(end)) / 6

    wick_history = integrate_cubic(
        lambda s: ((3 + s) * s**2 + (end - s) * (3 + s) * 2 * s) / 2
    )
    integrated_by_parts = integrate_cubic(lambda s: ((3 + s) - (end - s) / 2) * s**2)
    assert wick_history == integrated_by_parts
    assert wick_history == end**3 + 5 * end**4 / 24


def model_log_rate(delta):
    # For a=1 and g=4, subtract the minimum phase 16 to avoid underflow.
    # P(x)=x² exp(-1/x) times the integral below after z=1/u−1/x.
    grid = 360
    quadrature_step = 0.125
    radial_weights = [
        quadrature_step * exp(-quadrature_step * (index + 0.5))
        for index in range(256)
    ]
    openings = [(index + 0.5) * delta / grid for index in range(grid)]
    scaled_primitives = [
        x**2 * sum(
            weight / (1 + x * quadrature_step * (index + 0.5))**2
            for index, weight in enumerate(radial_weights)
        )
        for x in openings
    ]
    scaled_integral = 0.0
    for i, x in enumerate(openings):
        for j in range(grid - i - 1):
            y = openings[j]
            z = delta - x - y
            phase = delta / x + delta / y + 4 * delta / z
            scaled_integral += scaled_primitives[i] * scaled_primitives[j] * exp((16 - phase) / delta)
    return -16 + delta * log(scaled_integral * (delta / grid)**2)


def verify_log_rate():
    estimates = [model_log_rate(delta) for delta in (0.02, 0.008, 0.002)]
    errors = [abs(estimate + 16) for estimate in estimates]
    assert errors[0] > errors[1] > errors[2]
    assert errors[-1] < 0.13
    print("Model delta log integral:", ", ".join(f"{estimate:.6f}" for estimate in estimates))


def main():
    root = Path(__file__).resolve().parent.parent
    digests = {
        'radiation-fixed-clock-probe-endpoint': '98077657470e6820df3f8834aa567f4760bf659d83ea01a3ca5f73042c54903e',
        'radiation-proper-clock-reconstruction': 'd2c066cc4d9cffc5dd2dc2c2871e270bd6839770d8fe23e3077eeb3f644415c8',
        'radiation-nonlinear-causal-constraint': '88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641',
    }
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in digests]
    for path, expected in zip(paths, digests.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_minimizer()
    verify_integrated_residual()
    verify_log_rate()


if __name__ == '__main__':
    main()
