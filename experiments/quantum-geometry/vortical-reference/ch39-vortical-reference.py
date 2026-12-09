"""Exact transverse-material mode and covariance checks."""

from fractions import Fraction as F


def check_modes(m, sound_squared, momentum):
    polarization_longitudinal = (F(1), F(0), F(0))
    polarization_transverse = (F(0), F(1), F(0))
    wavevector = (momentum, 0, 0)
    longitudinal_div = sum(x*y for x, y in zip(wavevector, polarization_longitudinal))
    transverse_div = sum(x*y for x, y in zip(wavevector, polarization_transverse))
    assert m > 0 and sound_squared > 0
    assert m * sound_squared * longitudinal_div**2 > 0
    assert m * sound_squared * transverse_div**2 == 0

    # A time step for the free transverse canonical pair.
    time = F(2, 3)
    q0, p0 = F(1, 7), F(3, 5)
    q = q0 + time*p0/m
    assert q != q0
    assert q - time*p0/m == q0
    # The charge restricts p0 to zero, with the remaining q shift quotiented.
    assert q0 + time*F(0)/m == q0


def check_covariance(momentum):
    # A legitimate epoch Gaussian with suppressed vorticity momentum.
    q_variance = F((1 + momentum)**4, 2)
    p_variance = 1 / (4*q_variance)
    vorticity_variance = momentum**2 * p_variance
    assert q_variance*p_variance == F(1, 4)
    assert vorticity_variance == F(momentum**2, 2*(1 + momentum)**4)
    # It decays polynomially and fails the Fourier test at exponent four.
    assert momentum**4 * vorticity_variance >= F(momentum**2, 32)


def main():
    for momentum in (1, 2, 4, 16, 64):
        check_modes(F(3, 2), F(1, 4), momentum)
        check_covariance(momentum)
    print("Transverse restoring coefficients vanish, and longitudinal coefficients are positive.")
    print("Five exact Gaussian mode checks saturate uncertainty and retain singular vorticity.")


if __name__ == "__main__":
    main()
