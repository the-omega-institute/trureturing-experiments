import cmath
from fractions import Fraction as Q
from math import log, pi, sqrt


LIGHT = 0.5
HEAVY = sqrt(3) / 2
WAVE = 1 / sqrt(2)
C14 = 0.5
SCALED_COUPLING = 1


def matrix_terms(frequency, inverse_log):
    response = [0.0j] * 3
    derivative = [0.0j] * 3
    for speed in (LIGHT, HEAVY):
        wave_source = (1 - speed**2) / sqrt(C14)
        weights = (wave_source**2, -wave_source, 1)
        gap = speed**2 - frequency**2
        if speed == LIGHT:
            logarithm = cmath.log(-gap) - 1j * pi
        else:
            logarithm = cmath.log(gap)
        value = gap * (1 + inverse_log * logarithm)
        slope = -2 * frequency * (1 + inverse_log * (logarithm + 1))
        prefactor = 1 / (1920 * pi**2 * speed**3)
        for i, weight in enumerate(weights):
            response[i] += prefactor * weight * value
            derivative[i] += prefactor * weight * slope
    return response, derivative


def schur(frequency, inverse_log):
    response, derivative = matrix_terms(frequency, inverse_log)
    aa, ab, bb = response
    daa, dab, dbb = derivative
    shift = -0.5 - SCALED_COUPLING * bb
    constrained_shift = SCALED_COUPLING * ab / shift
    value = WAVE**2 - frequency**2 - SCALED_COUPLING * aa
    value -= SCALED_COUPLING**2 * ab**2 / shift
    slope = -2 * frequency - SCALED_COUPLING * (
        daa + 2 * constrained_shift * dab + constrained_shift**2 * dbb
    )
    return value, slope, constrained_shift


def pole(inverse_log):
    frequency = complex(WAVE)
    for _ in range(6):
        value, slope, _ = schur(frequency, inverse_log)
        frequency -= value / slope
    assert abs(schur(frequency, inverse_log)[0]) < 1e-14
    return frequency


def subtracted_integral_fixture():
    # Substitute u=t/(1-t) in the one-species, twice-subtracted integral.
    gap = 2
    cells = 256
    values = 0.5
    for index in range(1, cells):
        parameter = index / cells
        weight = 4 if index % 2 else 2
        values += weight * parameter / (parameter + gap * (1 - parameter))
    values = (values + 0.5) / (3 * cells)
    expected = gap * log(gap) - gap + 1
    assert abs(values - expected) < 2e-11


def main():
    assert Q(1, 2) - Q(1, 4) == Q(1, 4)
    assert (Q(1, 4) - Q(1, 2)) * (Q(3, 4)**2 / Q(1, 2)) / Q(1, 8) == -Q(9, 4)
    subtracted_integral_fixture()

    real_limit = pole(0)
    assert real_limit.imag == 0 and WAVE < real_limit.real < HEAVY
    _, slope, shift = schur(real_limit, 0)
    assert slope.real < 0 and slope.imag == 0
    light_projection = (1 - LIGHT**2) / sqrt(C14) - shift
    light_absorption = (real_limit**2 - LIGHT**2) * light_projection**2 / (
        1920 * pi * LIGHT**3
    )
    predicted = (SCALED_COUPLING * light_absorption / slope).real
    assert predicted < 0
    errors = []
    for logarithm in (10, 20, 40, 80):
        scaled = pole(1 / logarithm)
        assert scaled.imag < 0
        errors.append(abs(logarithm * scaled.imag / predicted - 1))
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
    assert errors[-1] < 1e-4
    print("Limiting real scaled pole:", real_limit.real)
    print("Coefficient of 1/log(K²/μ²) in Im(z/K):", predicted)


if __name__ == "__main__":
    main()
