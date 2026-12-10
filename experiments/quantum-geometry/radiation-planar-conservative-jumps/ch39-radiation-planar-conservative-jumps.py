"""Replay the exact Taub factor and reflection stress-flux rank."""

from fractions import Fraction as Q


def check_taub_factor() -> None:
    for numerator in range(1, 18):
        for denominator in range(1, 14):
            x = Q(numerator, denominator)
            residual = 4 * (x - 1) - (x*x - 1) * (1 + 1/x)
            assert x * residual == -(x - 1)**3
            assert (residual == 0) == (numerator == denominator)


def check_reflection_flux() -> None:
    for material_constant in (Q(1, 4), Q(1), Q(8, 3)):
        for speed in (Q(1, 5), Q(3, 5), Q(20, 21), Q(63, 64)):
            lorentz_squared = 1 / (1 - speed**2)
            # An arbitrary positive rest density cubed-root is set to 2.
            pressure = material_constant * (2**4) / 3
            enthalpy = 4 * pressure
            parallel = [
                [enthalpy * lorentz_squared - pressure,
                 enthalpy * lorentz_squared * speed],
                [enthalpy * lorentz_squared * speed,
                 enthalpy * lorentz_squared * speed**2 + pressure],
            ]
            reflected = [
                [parallel[0][0], -parallel[0][1]],
                [-parallel[1][0], parallel[1][1]],
            ]
            jump = [[right - left for right, left in zip(row, other)]
                    for row, other in zip(parallel, reflected)]
            coefficient = 2 * enthalpy * lorentz_squared * speed
            assert jump == [[0, coefficient], [coefficient, 0]]
            assert -(jump[1][0] * jump[0][1]) < 0


if __name__ == "__main__":
    check_taub_factor()
    check_reflection_flux()
    print("221 exact Taub factors and 12 planar stress ranks passed")
