"""Exact schedule norms and numerical replay of the thermal crossover."""

from fractions import Fraction
from math import expm1, log, pi, sin, sinh


def squared_linear_schedule(segments):
    return sum(
        width * (start**2 + start * finish + finish**2) / 3
        for width, start, finish in segments
    )


def thermal_integrands(u, ratio):
    if u == 0:
        return 2 / ratio, 0.0, 1 / (2 * ratio)
    quarter_sine_fourth = sin(u / 4)**4
    weight = 2 / (u * expm1(ratio * u))
    return (
        weight * 4 * sin(u / 2)**2,
        weight * 16 * quarter_sine_fourth,
        weight * 64 * quarter_sine_fourth / u**2,
    )


def thermal_corrections(ratio):
    cutoff = 40 / ratio
    subdivisions = 2 * max(256, int(32 * cutoff))
    step = cutoff / subdivisions
    totals = list(thermal_integrands(0, ratio))
    for index in range(1, subdivisions + 1):
        weight = 1 if index == subdivisions else 4 if index % 2 else 2
        values = thermal_integrands(step * index, ratio)
        for column, value in enumerate(values):
            totals[column] += weight * value
    return tuple(total * step / 3 for total in totals)


def log_sinh_ratio(argument):
    return log(sinh(argument) / argument)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    one = Fraction(1)
    half = Fraction(1, 2)
    zero = Fraction(0)
    square = squared_linear_schedule(((one, one, one),))
    echo = squared_linear_schedule(((half, one, one), (half, -one, -one)))
    triangle = squared_linear_schedule(((half, zero, one), (half, one, zero)))
    assert (square, echo, triangle) == (one, one, Fraction(1, 3))

    for ratio in (2.0, 1.0, 0.5, 0.125, 0.03125):
        square_numeric, echo_numeric, triangle_thermal = thermal_corrections(ratio)
        x = pi / ratio
        square_closed = 2 * log_sinh_ratio(x)
        echo_closed = 8 * log_sinh_ratio(x / 2) - square_closed
        assert abs(square_numeric - square_closed) < 1e-6
        assert abs(echo_numeric - echo_closed) < 1e-6
        assert 0 < echo_numeric < square_numeric

        triangle_scaled = ratio * (4 * log(2) + triangle_thermal)
        print(f"beta/T={ratio:g}: square correction={square_numeric:.6f}, "
              f"echo correction={echo_numeric:.6f}, ratio * triangle={triangle_scaled:.6f}")

    assert abs(triangle_scaled - 2 * pi / 3) < 0.02
    print("Exact thermal rate ratios are 1, 1 and 1/3.")


if __name__ == "__main__":
    main()
