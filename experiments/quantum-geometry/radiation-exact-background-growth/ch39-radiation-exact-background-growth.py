"""Replay the energy integration and the first short-lag growth correction."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def kernel_g(eta, source):
    lag = eta - source
    return eta * lag / source**3 + lag / (eta * source) - eta / (2 * source**2) + source**2 / (2 * eta**3)


def verify_energy_integration():
    gamma = Fraction(1, 360)
    slope = Fraction(2, 7)
    for eta in map(Fraction, (3, 8, 24, 51)):
        for source in (Fraction(2), eta / 2, eta - Fraction(1, 10), eta):
            lag = eta - source
            geometric = kernel_g(eta, source)
            assert 0 <= geometric <= 4 * lag**2 / source**3
            short_lag_primitive = lag**3 / 3
            direct_integral = eta * lag * (slope / 2 + gamma / source**3)
            wick_primitive = (-slope * (eta**2 - source**2) / 2
                              - gamma / eta + gamma / source + short_lag_primitive)
            metric_integral = eta * source**2 * (
                slope / 2 * (1 / source - 1 / eta)
                - gamma / 2 * (1 / source**4 - 1 / eta**4)
            )
            assert direct_integral + wick_primitive + metric_integral == short_lag_primitive + gamma * geometric
            coefficient, maximum = Fraction(2), Fraction(1, 2)
            old_kernel = coefficient * eta * source * lag - eta * source**2 / 60 * (source**-4 - eta**-4)
            added_bound = maximum * lag**2 + 4 * gamma * geometric
            lower = eta * lag * (coefficient * source - maximum - (Fraction(1, 15) + 16 * gamma) / source**3)
            assert old_kernel - added_bound >= lower >= 0


def simpson(function, stop, intervals=12000):
    step = stop / intervals
    odd = math.fsum(function(index * step) for index in range(1, intervals, 2))
    even = math.fsum(function(index * step) for index in range(2, intervals, 2))
    return step / 3 * (function(0) + function(stop) + 4 * odd + 2 * even)


def verify_sharp_correction():
    # f(k)=1 on [0,1] is a bounded diagnostic spectrum of total mass one.
    # The primitive's signed Taylor remainder is controlled by its second moment.
    gamma = 1 / 360

    def lag_primitive(lag):
        return lag**3 / 3 - lag**5 / 45 + 2 * lag**7 / 1575

    for wave_number in (0.7, 1.3, 2.1):
        target = 8 / wave_number**4
        first_correction = 8 / wave_number - 4 / (3 * wave_number**2) + 3 * gamma * wave_number
        errors = []
        for eta in (150, 300):
            def integrand(x):
                source = eta - x / eta
                ratio = math.sqrt(source / eta) * math.exp(
                    -wave_number * x + wave_number * x**2 / (2 * eta**2)
                )
                return 4 * eta**3 * ratio * (
                    lag_primitive(x / eta) + gamma * kernel_g(eta, source)
                )
            sampled = simpson(integrand, 35 / wave_number)
            relative_error = sampled / target - 1
            assert math.isclose(eta**2 * relative_error, first_correction, rel_tol=0.001)
            errors.append(abs(relative_error))
        assert errors[1] < errors[0] / 3.8


def main():
    root = Path(__file__).resolve().parent.parent
    if len(sys.argv) == 4:
        inputs = [Path(arg) for arg in sys.argv[1:]]
    else:
        inputs = [
            root / slug / "README.md" for slug in
            ("radiation-infrared-anomaly-cancellation", "radiation-linear-retarded-constraint",
             "radiation-retarded-growth")
        ]
    expected = (
        "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
        "61a48f2fdc0af26e7778e0f8326cb5945cea9400ef549bc613a9f4221ee29897",
        "ad97494a62f01738e585a27a97216d5971f42f9c716d544b539c7439622546f1",
    )
    for file, digest in zip(inputs, expected, strict=True):
        assert sha256(file.read_bytes()).hexdigest() == digest
    verify_energy_integration()
    verify_sharp_correction()
    print("Infrared energy integration, causality inputs and sharp-kernel checks passed")


if __name__ == "__main__":
    main()
