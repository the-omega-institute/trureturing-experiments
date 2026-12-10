"""Replay the Gaussian factor and the translated one-coordinate energy."""

from fractions import Fraction as Q
from math import exp, isclose, pi, sqrt


def verify_square():
    checks = 0
    for center in (Q(-3), Q(-1, 2), Q(0), Q(5, 3)):
        for offset in (Q(-5), Q(-1, 3), Q(1, 7), Q(4)):
            for slope in (Q(1, 2), Q(1), Q(7, 3)):
                position = center + offset
                original = -(center - position)**2 + slope*position
                shifted = -(position-center-slope/2)**2 + slope*center + slope**2/4
                assert original == shifted
                checks += 1
    return checks


def verify_scales():
    checks = 0
    direction = (Q(11, 9), Q(-2, 3))
    offset = (Q(-1, 2), Q(5, 7))

    def shape(point):
        return 3*point[0] - 2*point[1]

    for amplitude in (Q(1), Q(7, 3), Q(17), Q(203)):
        translated = tuple(amplitude*base+delta for base, delta in zip(direction, offset))
        assert shape(translated) - amplitude*shape(direction) == shape(offset)
        for first, middle, last in ((Q(0), Q(1), Q(2)), (Q(4), Q(1), Q(-2))):
            phase = lambda start, end: (end**2 - start**2) / 2
            assert phase(first, middle) + phase(middle, last) == phase(first, last)
            checks += 1
    return checks


def verify_gaussian():
    checks = 0
    width = 20 / 8192
    for center in (-2, 0, 1):
        for slope in (0.5, 1, 2):
            integral = width * sum(
                exp(-offset**2 + slope*(center + offset))
                for index in range(8192)
                for offset in [-10 + (index + 0.5)*width]
            ) / sqrt(pi)
            assert isclose(integral, exp(slope*center+slope**2/4), rel_tol=1e-11)
            checks += 1
    return checks


if __name__ == "__main__":
    print(f"{verify_square()} exact Gaussian square completions passed")
    print(f"{verify_scales()} exact translation and phase additivity fixtures passed")
    print(f"{verify_gaussian()} Gaussian quadrature fixtures passed")
