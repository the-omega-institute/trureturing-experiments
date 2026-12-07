"""Exact checks of the axial tensor mode normalizations."""

from fractions import Fraction as Q


def check_background() -> None:
    transverse = Q(-1, 2)
    axial = Q(2)
    c2 = Q(7, 2)
    assert 2 * transverse + axial == 1
    assert 2 * transverse**2 + axial**2 == 1 + c2

    epsilon = Q(1, 10)
    time = Q(3)
    scale = 1 + epsilon * time
    transverse_hubble = transverse * epsilon / scale
    assert transverse_hubble**2 == epsilon**2 / (4 * scale**2) > 0

    # d eta/dt=b^-1 and a=sqrt(-epsilon eta).
    eta = -1 / (epsilon * scale)
    eta_derivative = scale**-2
    assert eta_derivative * scale**axial == 1
    assert -epsilon * eta == 1 / scale
    conformal_potential = Q(1, 2) * (Q(1, 2) - 1) / eta**2
    assert conformal_potential == -1 / (4 * eta**2)
    print("exact curved Kasner coefficients and tensor conformal potential")


def check_wronskians() -> None:
    eta = Q(-5, 4)
    wave_number = Q(7, 3)
    argument = -wave_number * eta
    # Hankel argument Wronskian is -4i/(pi*x). The squared
    # prefactor is -pi*eta/4 and the derivative of x is -K.
    canonical_wronskian_over_i = (-eta / 4) * (-wave_number) * (-4 / argument)
    assert canonical_wronskian_over_i == 1

    # Strip the shared sqrt(-eta) from the zero-mode ODE. For the
    # logarithmic solution, the independent two derivative terms cancel.
    assert Q(1, 2) * Q(-1, 2) / eta**2 + 1 / (4 * eta**2) == 0
    assert 2 * Q(1, 2) / eta**2 - 1 / eta**2 == 0
    assert (-eta) * (1 / eta) == -1
    print("nonzero Hankel Wronskian i; real zero-mode Wronskian -1")


if __name__ == "__main__":
    check_background()
    check_wronskians()
