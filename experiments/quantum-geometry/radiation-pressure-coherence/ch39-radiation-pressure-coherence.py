"""Replay Weber coherence with the leading three-dimensional stationary phase."""

from cmath import exp, log
from math import pi, sqrt


def log_gamma(z):
    # Shift to Re(z) >= 16, then apply the first six Stirling correction terms.
    correction = 0j
    while z.real < 16:
        correction += log(z)
        z += 1
    series = 1 / (12 * z) - 1 / (360 * z**3) + 1 / (1260 * z**5)
    series += -1 / (1680 * z**7) + 1 / (1188 * z**9) - 691 / (360360 * z**11)
    return (z - 0.5) * log(z) - z + log(2 * pi) / 2 + series - correction


def coherence(kappa):
    b = kappa * kappa / 2
    alpha = sqrt(2 * pi) * exp(-pi * b / 2 - 1j * b * log(2) - log_gamma(0.5 - 1j * b))
    assert abs(abs(alpha)**2 - 1 - exp(-2 * pi * b).real) < 2e-12
    return 1j * exp(-pi * b) * alpha


def integral(samples, step, phase, power):
    result = 0j
    for j, value in enumerate(samples):
        radius = j * step
        weight = 1 if j in (0, len(samples) - 1) else (4 if j % 2 else 2)
        result += weight * value * radius**power * exp(-1j * phase * radius**2)
    return 4 * pi * step * result / 3


def main():
    panels = 32768
    step = 4 / panels
    samples = [coherence(j * step) for j in range(panels + 1)]
    origin = 1j * sqrt(2)
    assert abs(samples[0] - origin) < 1e-13
    expected = {
        2: origin * pi**1.5 * exp(-3j * pi / 4),
        4: origin * 1.5 * pi**1.5 * exp(-5j * pi / 4),
    }
    for power, limit in expected.items():
        errors = []
        for phase in (64, 128, 256):
            coarse = integral(samples[::2], 2 * step, phase, power)
            fine = integral(samples, step, phase, power)
            scale = phase**((power + 1) / 2)
            assert abs(fine - coarse) * scale < 3e-7
            errors.append(abs(scale * fine / limit - 1))
        assert errors[-1] < 0.05 and errors[-1] < errors[0] / 3, errors
        print(f"radial power {power}, relative errors {', '.join(f'{x:.6g}' for x in errors)}")


if __name__ == "__main__":
    main()
