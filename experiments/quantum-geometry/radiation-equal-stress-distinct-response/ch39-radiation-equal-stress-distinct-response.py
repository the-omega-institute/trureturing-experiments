"""Replay the signed spectral perturbation and a positive Volterra comparison."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


SPLINE_ORDER = 16
WIDTH = Fraction(1, 20)
CENTER = Fraction(3, 5)


def compact_lag(time, derivative=0):
    # A unit-integral convolution of 16 uniform densities, translated to CENTER.
    argument = time - CENTER + SPLINE_ORDER * WIDTH / 2
    if not 0 < argument < SPLINE_ORDER * WIDTH:
        return Fraction(0)
    degree = SPLINE_ORDER - 1 - derivative
    terms = (
        (-1)**index * math.comb(SPLINE_ORDER, index) * (argument - index * WIDTH)**degree
        for index in range(SPLINE_ORDER + 1) if argument > index * WIDTH
    )
    return sum(terms) / (WIDTH**SPLINE_ORDER * math.factorial(degree))


def spectrum(momentum):
    frequency = 2 * momentum
    argument = frequency * float(WIDTH) / 2
    if argument == 0:
        return 0.0
    return (
        -2 * frequency**3 * math.sin(float(CENTER) * frequency)
        * (math.sin(argument) / argument)**SPLINE_ORDER / math.pi
    )


def simpson(function, stop, steps):
    spacing = stop / steps
    odd = math.fsum(function(index * spacing) for index in range(1, steps, 2))
    even = math.fsum(function(index * spacing) for index in range(2, steps, 2))
    return spacing * (function(0) + function(stop) + 4 * odd + 2 * even) / 3


def verify_inverse():
    for time in map(Fraction, ("0.11", "0.39", "0.55", "0.75", "0.94", "1.07")):
        floating_time = float(time)

        def wick_integrand(momentum):
            sine = math.sin(momentum * floating_time) / momentum if momentum else floating_time
            return spectrum(momentum) * sine**2

        def primitive_integrand(momentum):
            if momentum == 0:
                return 0.0
            return spectrum(momentum) * (
                floating_time / (2 * momentum**2) - math.sin(2 * momentum * floating_time) / (4 * momentum**3)
            )

        wick = simpson(wick_integrand, 400, 32768)
        primitive = simpson(primitive_integrand, 400, 32768)
        assert math.isclose(wick, float(compact_lag(time, 1)), abs_tol=2e-11)
        assert math.isclose(primitive, float(compact_lag(time)), abs_tol=2e-11)

    for order in (0, 2, 4):
        absolute_scale = simpson(lambda k: abs(k**order * spectrum(k)), 400, 32768)
        moment = simpson(lambda k: k**order * spectrum(k), 400, 32768)
        assert abs(moment) < 1e-10 * absolute_scale


def verify_order():
    # A positive discretized convolution equation with a delayed decrease.
    spacing = Fraction(1, 40)
    times = [index * spacing for index in range(81)]
    base_kernel = [Fraction(1, 1 + time) for time in times]
    changed_kernel = [weight - Fraction(1, 100) * compact_lag(time)
                      for time, weight in zip(times, base_kernel, strict=True)]
    assert min(changed_kernel) > 0

    # Exact rationals keep the strict ordering visible at the first affected cell.
    values = []
    for kernel in (base_kernel, changed_kernel):
        response = []
        for index, time in enumerate(times):
            source = time**2 * (1 - time)**2 if 0 < time < 1 else Fraction(0)
            memory = sum(kernel[index - previous] * response[previous] for previous in range(index))
            response.append(source + spacing * memory)
        values.append(response)

    first, second = values
    first_index = next(index for index, time in enumerate(times) if compact_lag(time) > 0)
    assert first[:first_index + 1] == second[:first_index + 1]
    assert all(earlier > later for earlier, later in zip(first[first_index + 1:], second[first_index + 1:], strict=True))


def main():
    root = Path(__file__).resolve().parent.parent
    inputs = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 3 else [
        root / "radiation-infrared-anomaly-cancellation" / "README.md",
        root / "radiation-exact-background-growth" / "README.md",
    ]
    for path, expected in zip(inputs, ("88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62", "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c"), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_inverse()
    verify_order()
    print("Compact lag recovery, even moment cancellation and ordered Volterra replay passed")


if __name__ == "__main__":
    main()
