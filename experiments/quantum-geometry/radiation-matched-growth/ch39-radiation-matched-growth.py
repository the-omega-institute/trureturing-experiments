"""Replay the exact proper-time lag factor and endpoint decay."""

from hashlib import sha256
import math
from pathlib import Path
import sys


def simpson(function, start, stop, intervals=16000):
    spacing = (stop - start) / intervals
    odd = math.fsum(function(start + index * spacing) for index in range(1, intervals, 2))
    even = math.fsum(function(start + index * spacing) for index in range(2, intervals, 2))
    return spacing * (function(start) + function(stop) + 4 * odd + 2 * even) / 3


def verify_lag_transform():
    scale, hbar, amplitude, pole = 3.2, 1.0, 0.83, 0.71
    left, right = 0.22, 0.67
    for time in (100, 300, 900):
        eta = math.sqrt(2 * time / scale)
        earliest = scale * (eta - right)**2 / 2
        latest = scale * (eta - left)**2 / 2

        def proper_integrand(source_time):
            source = math.sqrt(2 * source_time / scale)
            lag = eta - source
            kernel = -4 * amplitude * lag**3 / (3 * scale * hbar * math.sqrt(eta * source))
            return kernel * math.exp(-pole * (time - source_time))

        def lag_integrand(lag):
            kernel = -4 * amplitude * lag**3 / (3 * hbar) * math.sqrt(1 - lag / eta)
            phase = -pole * math.sqrt(2 * scale * time) * lag + pole * scale * lag**2 / 2
            return kernel * math.exp(phase)

        proper = simpson(proper_integrand, earliest, latest, 3000)
        conformal = simpson(lag_integrand, left, right, 3000)
        assert math.isclose(proper, conformal, rel_tol=2e-12)


def verify_endpoint():
    pole, scale, lower, upper = 0.71, 3.2, 0.22, 0.67
    rate = pole * math.sqrt(2 * scale)
    beta = rate * lower
    errors = []
    for time in (1e5, 1e6, 1e7):
        root = math.sqrt(time)

        def scaled_density(lag):
            envelope = (lag - lower)**4 * (upper - lag)**4
            return envelope * math.exp(-rate * root * (lag - lower) + pole * scale * lag**2 / 2)

        value = simpson(scaled_density, lower, upper)
        exact_future = simpson(
            lambda lag: scaled_density(lag) * 2 * (root / (rate * lag) + 1 / (rate * lag)**2),
            lower, upper,
        )
        errors.append(abs(exact_future / (root * value) - 2 / beta))
    assert errors[2] < errors[1] / 2.5 and errors[1] < errors[0] / 2.5
    assert errors[2] < 0.02


def verify_kernel_coefficient():
    pole, scale, total, hbar = 0.71, 3.2, 0.83, 1.0
    correction = 2 * total / (hbar * scale**2 * pole**4)
    predicted = -total / (3 * hbar * scale**2)
    weighted = simpson(lambda lag: predicted * lag**3 * math.exp(-pole * lag), 0, 60 / pole)
    assert math.isclose(weighted, -correction, rel_tol=1e-11)
    for lag in (0.2, 0.7, 1.3):
        time = 10000
        eta = math.sqrt(2 * time / scale)
        source = math.sqrt(2 * (time - lag) / scale)
        conformal_lag = 2 * lag / (scale * (eta + source))
        kernel = -4 * total * conformal_lag**3 / (3 * scale * hbar * math.sqrt(eta * source))
        assert math.isclose(time**2 * kernel, predicted * lag**3, rel_tol=0.0002)


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 4 else [
        root / "radiation-infrared-anomaly-cancellation" / "README.md",
        root / "radiation-exact-background-growth" / "README.md",
        root / "radiation-equal-stress-distinct-response" / "README.md",
    ]
    expected = (
        "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
        "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c",
        "3e2cc9269cbf80e70cb083c43f382a5a38a5e2ff569d30fc1edebe6dc6978947",
    )
    for path, digest in zip(paths, expected, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_lag_transform()
    verify_endpoint()
    verify_kernel_coefficient()
    print("Proper-time lag, endpoint tail and infrared kernel correction fixtures passed")


if __name__ == "__main__":
    main()
