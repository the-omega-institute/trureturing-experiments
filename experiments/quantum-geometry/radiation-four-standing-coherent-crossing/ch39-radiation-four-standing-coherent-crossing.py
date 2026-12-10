"""Replay exact time normalization and cutoff form comparisons."""

from fractions import Fraction as Q


def check_pressure_derivative():
    checks = 0
    for scale in (Q(1, 40), Q(1, 20), Q(1, 10)):
        for root in (Q(1), Q(3, 2), Q(2), Q(8), Q(99)):
            squared = root**2 - 1/root
            pressure = 12*root - 3/root**2
            slope = 6/root
            derivative = (2*squared*slope - pressure)/scale**2
            assert derivative == -9/(scale**2*root**2)
            assert -9/scale**2 <= derivative < 0
            checks += 1
    return checks


def check_radiation_scaling():
    reference_scale = Q(3, 4)
    reference_rate = Q(2, 3)
    checks = 0
    for amplitude in (Q(1, 10), Q(2), Q(9, 7), Q(3)):
        scale = reference_scale*amplitude
        rate = reference_rate/amplitude**2
        clock_parameter = (scale*rate)**-2
        momentum_scale = scale**3*rate
        assert clock_parameter == (reference_scale*reference_rate)**-2*amplitude**2
        assert momentum_scale == reference_scale**3*reference_rate*amplitude
        assert 2*scale*rate*momentum_scale == 2*reference_scale**4*reference_rate**2
        checks += 1
    return checks


def check_cutoff_comparison():
    checks = 0
    for fraction in (Q(0), Q(1, 4), Q(2, 3), Q(1)):
        for earlier in (Q(1, 4), Q(1), Q(10), Q(256)):
            later = earlier * Q(7, 6)
            cut_earlier = 1 - fraction + fraction*earlier
            cut_later = 1 - fraction + fraction*later
            assert 0 <= cut_later-cut_earlier <= cut_earlier/6
            assert cut_earlier <= 1 + earlier
            checks += 1
    return checks


if __name__ == "__main__":
    print(f"{check_pressure_derivative()} exact pressure derivative fixtures passed")
    print(f"{check_radiation_scaling()} exact radiation clock and momentum scalings passed")
    print(f"{check_cutoff_comparison()} exact uniform cutoff comparisons passed")
