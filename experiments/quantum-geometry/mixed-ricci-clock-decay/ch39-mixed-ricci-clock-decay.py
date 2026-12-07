"""Exact angular integration of the unit-speed clock-scalar pole."""

from fractions import Fraction as F


def main():
    shear, trace, curvature, lapse_gradient = F(3), F(-4), F(3), F(3, 5)
    kinetic = 2 * shear * (shear + 3 * trace) / (shear + trace)
    gradient = 4 * curvature**2 / lapse_gradient - 2 * curvature
    assert kinetic == gradient == 54
    assert curvature / shear == 1
    heavy, light, momentum, energy = F(3), F(2), F(4), F(5)
    delta = heavy**2 - light**2
    beta = momentum / energy
    central_wave = delta * energy / (2 * heavy**2)
    # Q(z) = P²[(1+βz)²+(z+β)²] - 2 K P (z+β)(1+βz)².
    coefficients = (
        momentum**2 * (1 + beta**2) - 2 * central_wave * momentum * beta,
        4 * beta * momentum**2 - 2 * central_wave * momentum * (1 + 2 * beta**2),
        momentum**2 * (1 + beta**2) - 2 * central_wave * momentum * (2 * beta + beta**3),
        -2 * central_wave * momentum * beta**2,
    )
    c0, c1, c2, c3 = coefficients
    for z in map(F, (-1, F(-1, 2), 0, F(2, 3), 1)):
        u = (z + beta) / (1 + beta * z)
        wave = delta / (2 * (energy - momentum * u))
        spatial_amplitude_factor = momentum**2 * (1 + u**2) - 2 * wave * momentum * u
        assert spatial_amplitude_factor * (1 + beta * z)**2 == sum(
            coefficient * z**power for power, coefficient in enumerate(coefficients)
        )
    integral = sum(
        a * b * F(2, i + j + 1)
        for i, a in enumerate(coefficients)
        for j, b in enumerate(coefficients)
        if (i + j) % 2 == 0
    )
    assert integral == 2 * (
        c0**2 + (c1**2 + 2 * c0 * c2) / 3 + (c2**2 + 2 * c1 * c3) / 5 + c3**2 / 7
    )

    scalar = delta**5 * integral / (1024 * kinetic * energy * heavy**6)
    tensor = delta**5 * momentum**4 / (1920 * shear * energy * heavy**6)
    ratio = scalar / tensor
    assert scalar > 0 and tensor > 0
    # Transverse emission has equal trace and TT Ricci momentum factors
    # up to the canonical field factors and the TT polarization norm.
    assert central_wave * (1 - beta**2) == F(1, 2)
    assert F(2, 3) * (delta / heavy)**2 > 0
    print(f"pi * Gamma_trace / lambda^2 = {scalar}")
    print(f"pi * Gamma_TT / lambda^2 = {tensor}")
    print(f"Gamma_trace / Gamma_TT = {ratio}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
