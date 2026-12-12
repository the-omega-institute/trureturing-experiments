"""Check the massive coherence moment on an exact quadratic scale factor."""

from cmath import exp as complex_exp
from math import exp, pi, sqrt


def simpson(function, endpoint, panels):
    step = endpoint / panels
    result = function(0) + function(endpoint)
    result += sum((4 if j % 2 else 2) * function(j * step)
                  for j in range(1, panels))
    return step * result / 3


def profiles(k):
    squeezing = exp(-k * k)
    number = squeezing**2
    return number, squeezing * sqrt(1 + number)


def radial(function, panels):
    return simpson(lambda k: k * k * function(k), 8, panels) / (2 * pi**2)


def first_jet_coefficients(eta, k):
    # m=1, xi=1/6, a=eta^2. Factor exp(-2 i t) out of the pressure.
    a = eta**2
    omega = sqrt(k * k + a * a)
    frequency_slope = 2 * eta**3 / omega
    phase_lag = k * k / eta * simpson(
        lambda x: 1 / (sqrt(1 + k*k*x**4/eta**4) + 1), 1, 24)
    mode_squared = complex_exp(2j * phase_lag) / (2 * omega)
    derivative_ratio = -1j * omega - frequency_slope / (2 * omega)
    energy = (abs(derivative_ratio)**2 + omega**2) / (2 * omega * a)
    pressure = (derivative_ratio**2 + k*k - a*a) * mode_squared / (3 * a)
    return energy, pressure


def check_momentum():
    expected_energy = radial(lambda k: profiles(k)[0], 2048)
    expected_pressure = -radial(lambda k: profiles(k)[1], 2048) / 3
    assert expected_energy > 0 and expected_pressure < 0
    errors = []
    for eta in (32, 64, 128):
        def weighted(k):
            energy, pressure = first_jet_coefficients(eta, k)
            number, coherence = profiles(k)
            return number * energy, coherence * pressure

        energy = radial(lambda k: weighted(k)[0], 1024)
        pressure = radial(lambda k: weighted(k)[1], 1024)
        fine = radial(lambda k: weighted(k)[1], 2048)
        assert abs(fine - pressure) < 1e-12
        assert abs(energy - expected_energy) < 1e-6 * expected_energy
        errors.append(abs(fine / expected_pressure - 1))
    assert errors[-1] < 0.02 and errors[-1] < errors[0] / 3
    print(f"Relative pressure coefficient errors at eta=32, 64, 128: {errors}")


def check_frequency_projection():
    # Two masses have a shared nonzero frequency only when their masses coincide.
    weighted_coherence = ((1, 1 + 2j), (1, -1 - 2j), (2, 1.5 - 0.5j))

    def exponential_mean(frequency):
        if frequency == 0:
            return 1
        duration = 60 * pi
        return (complex_exp(1j * frequency * duration) - 1) / (1j * frequency * duration)

    for mass, expected in ((1, 0j), (2, 1.5 - 0.5j)):
        measured = sum(weight * exponential_mean(2 * (mass - source))
                       + weight.conjugate() * exponential_mean(2 * (mass + source))
                       for source, weight in weighted_coherence)
        assert abs(measured - expected) < 1e-12
    print("The projection cancels one mass and detects the other")


if __name__ == "__main__":
    check_momentum()
    check_frequency_projection()
