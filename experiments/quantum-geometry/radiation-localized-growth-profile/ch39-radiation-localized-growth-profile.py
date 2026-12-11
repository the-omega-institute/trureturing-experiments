"""Replay the leading Gaussian asymptotics for two localized forcing profiles."""

from hashlib import sha256
from math import cos, exp, pi, sin, sqrt
from pathlib import Path
import sys


def simpson(function, upper, panels):
    step = upper / panels
    total = function(0) + function(upper)
    total += 4 * sum(function(index * step) for index in range(1, panels, 2))
    total += 2 * sum(function(index * step) for index in range(2, panels, 2))
    return total * step / 3


def sinc(x):
    return sin(x) / x if x else 1.0


def sinc_prime(x):
    if abs(x) < 0.01:
        return -x / 3 + x**3 / 30 - x**5 / 840
    return (x * cos(x) - sin(x)) / x**2


def growing_coefficient(k):
    growth = sqrt(1 - k * k)
    time_transform = simpson(lambda t: exp(-growth * t) * t**4 * (1 - t)**4, 1, 48)
    spatial_transform = 4 * pi * simpson(
        lambda r: r * r * (1 - r * r)**4 * sinc(k * r), 1, 48
    )
    return time_transform * spatial_transform / (2 * growth)


def scaled_profiles(time, radius):
    # Keep the low spatial frequencies of the growing branch. The proof
    # bounds the remainder exponentially, and this fixture isolates its limit.
    upper = sqrt(time) / 2

    def common(v):
        k = v / sqrt(time)
        growth = sqrt(1 - k * k)
        return v * v * growing_coefficient(k) * exp(-v * v / (1 + growth))

    zeroth = simpson(lambda v: common(v) * sinc(v * radius), upper, 160) / (2 * pi**2)
    first = simpson(lambda v: common(v) * v * sinc_prime(v * radius), upper, 160) / (2 * pi**2)
    return zeroth, first


def verify_profiles():
    # For m=1 the inverse Fourier transform of exp(-|v|^2/2) has this normalization.
    constant = growing_coefficient(0) / (2 * pi)**1.5
    for radius in (0, 0.6, 1.2):
        target = constant * exp(-radius * radius / 2)
        errors = []
        for time in (40, 100, 240):
            value, derivative = scaled_profiles(time, radius)
            errors.append(max(abs(value - target), abs(derivative + radius * target)) / constant)
        assert errors[2] < errors[1] < errors[0]
        assert errors[2] < 0.01
        print(f"radius={radius:g}, t=240 combined error / Gaussian peak={errors[2]:.6g}")


def main():
    root = Path(__file__).resolve().parent.parent
    default_source = root / "radiation-frozen-spacetime-response" / "README.md"
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else default_source
    assert sha256(source.read_bytes()).hexdigest() == "2913037103ed635fe8cb8c6d6ece2d36a9ef19ec6693899f159aafb5ef655658"
    verify_profiles()


if __name__ == "__main__":
    main()
