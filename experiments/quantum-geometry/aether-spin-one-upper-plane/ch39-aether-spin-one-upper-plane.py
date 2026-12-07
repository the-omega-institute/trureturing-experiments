import cmath
from math import pi, sqrt


SPEEDS = (0.5, sqrt(3) / 2)
COUPLING = 4.0
C14 = 0.5


def scaled_matrix(frequency, inverse_log):
    entries = [0.5 - frequency**2, 0.0, -0.5]
    derivatives = [-2 * frequency, 0.0, 0.0]
    for speed in SPEEDS:
        wave = (1 - speed**2) / sqrt(C14)
        outer = (wave**2, -wave, 1)
        weight = 1 / (1920 * pi**2 * speed**3)
        gap = speed**2 - frequency**2
        branch = cmath.log(-gap) - 1j * pi
        for i, component in enumerate(outer):
            entries[i] -= COUPLING * weight * component * gap * (1 + inverse_log * branch)
            derivatives[i] += 2 * frequency * COUPLING * weight * component * (
                1 + inverse_log * (branch + 1)
            )
    return entries, derivatives


def shift_schur(frequency, inverse_log):
    entries, derivatives = scaled_matrix(frequency, inverse_log)
    aa, ab, bb = entries
    da, dab, db = derivatives
    wave_component = -ab / aa
    value = bb - ab**2 / aa
    slope = db + 2 * wave_component * dab + wave_component**2 * da
    return value, slope, wave_component


def root(start, inverse_log):
    frequency = complex(start)
    for _ in range(7):
        value, slope, _ = shift_schur(frequency, inverse_log)
        frequency -= value / slope
    assert abs(shift_schur(frequency, inverse_log)[0]) < 1e-13
    return frequency


def main():
    ubb = sum(1 / (1920 * pi**2 * speed**3) for speed in SPEEDS)
    leading_estimate = sqrt(1 / (2 * COUPLING * ubb))
    limiting = root(leading_estimate, 0)
    assert limiting.imag == 0 and limiting.real > SPEEDS[-1]
    _, slope, wave_component = shift_schur(limiting, 0)
    assert slope.real > 0 and wave_component.real != 0
    residue = (wave_component**2 / slope).real
    assert residue > 0

    absorption = 0.0
    for speed in SPEEDS:
        source = (1 - speed**2) / sqrt(C14) * wave_component.real - 1
        absorption += (limiting.real**2 - speed**2) * source**2 / (1920 * pi * speed**3)
    coefficient = (COUPLING * absorption / slope).real
    assert coefficient > 0
    errors = []
    for logarithm in (320, 640, 1280, 2560, 5120):
        actual = root(limiting, 1 / logarithm)
        assert actual.imag > 0
        errors.append(abs(logarithm * actual.imag / coefficient - 1))
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
    assert errors[-1] < 3e-3
    print("Limiting large scaled frequency:", limiting.real)
    print("Wave residue in the scaled inverse:", residue)
    print("Positive coefficient of 1/log(K²/μ²) in Im(z/K):", coefficient)


if __name__ == "__main__":
    main()
