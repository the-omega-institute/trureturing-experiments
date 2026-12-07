"""Rational checks for positive-energy torus reference recoil."""

from fractions import Fraction as Q
from math import isqrt


S_START = Q(1)
S_END = Q(2025, 1024)
RESCALED_MOMENTUM = Q(4, 3)
ACOUSTIC_SPEED = Q(1, 2)


def square_root_bounds(value):
    """Return outward rational bounds of width 10^-12 for a square root."""
    denominator = 10**12
    scaled = value.numerator * denominator**2 // value.denominator
    numerator = isqrt(scaled)
    lower = Q(numerator, denominator)
    upper = Q(numerator + 1, denominator)
    assert lower**2 <= value <= upper**2
    return lower, upper


def horizontal_phase_bounds(mass, momentum):
    """Enclose the time integral of the horizontal energy for s=1+t."""
    if momentum == 0:
        exact = mass * (S_END - S_START)
        return exact, exact

    start_low, start_high = square_root_bounds(mass**2 + S_START * momentum**2)
    end_low, end_high = square_root_bounds(mass**2 + S_END * momentum**2)
    factor = Q(2, 3) / momentum**2
    return (factor * (end_low**3 - start_high**3),
            factor * (end_high**3 - start_low**3))


def primitive(value):
    """Primitive in the variable sqrt(1+s q^2) for the drift integral."""
    return value**3 / 3 - value


def check_timelike_acoustic_pair():
    root_start, root_end = Q(1), Q(45, 32)
    energy_start, energy_end = Q(5, 3), Q(17, 8)
    q = RESCALED_MOMENTUM
    assert root_start**2 == S_START and root_end**2 == S_END
    assert energy_start**2 == 1 + S_START * q**2
    assert energy_end**2 == 1 + S_END * q**2
    speed_squared_start = S_START * q**2 / energy_start**2
    speed_squared_end = S_END * q**2 / energy_end**2
    assert speed_squared_start == Q(16, 25)
    assert speed_squared_end == Q(225, 289)
    assert (1 - ACOUSTIC_SPEED)**2 < speed_squared_start < speed_squared_end < 1

    metric_length = Q(2, 3) * (root_end**3 - root_start**3)
    acoustic_length = ACOUSTIC_SPEED * metric_length
    drift = 2 * (primitive(energy_end) - primitive(energy_start)) / q**3
    unshifted = drift + acoustic_length
    assert metric_length == Q(58357, 49152)
    assert acoustic_length == Q(58357, 98304)
    assert drift == Q(49643, 49152)
    assert unshifted == Q(157643, 98304) < 2  # Half period is pi > 2.
    assert unshifted - metric_length == Q(13643, 32768) > 0
    assert unshifted - drift == acoustic_length
    print(f"Timelike acoustic fixture: unshifted margin {unshifted - metric_length}")


def check_anisotropic_hessian():
    s, mass = S_END, Q(3)
    inverse_metric_diagonal = (s, s, s**-4)
    momentum = (mass * RESCALED_MOMENTUM, Q(0), Q(0))
    energy = mass * Q(17, 8)
    assert energy**2 == mass**2 + sum(
        weight * component**2 for weight, component in zip(inverse_metric_diagonal, momentum)
    )
    metric_momentum = tuple(
        weight * component for weight, component in zip(inverse_metric_diagonal, momentum)
    )
    # With the momentum along x, the Hessian has diagonal entries of two types.
    hessian_diagonal = tuple(
        weight / energy - component**2 / energy**3
        for weight, component in zip(inverse_metric_diagonal, metric_momentum)
    )
    assert hessian_diagonal == (s * mass**2 / energy**3, s / energy, s**-4 / energy)
    assert all(0 < entry <= weight / mass
               for entry, weight in zip(hessian_diagonal, inverse_metric_diagonal))


def check_finite_differences_and_band():
    for mass in (Q(1, 4), Q(1), Q(7)):
        rest_low, rest_high = horizontal_phase_bounds(mass, 0)
        first_low, first_high = horizontal_phase_bounds(mass, 1)
        second_low, second_high = horizontal_phase_bounds(mass, 2)
        difference_low = second_low - 2 * first_high + rest_low
        difference_high = second_high - 2 * first_low + rest_high
        assert 0 < difference_low <= difference_high < Q(58357, 49152)

    # A horizontal spectator one lattice unit away from the center Mq.
    mass = Q(12)
    center = mass * RESCALED_MOMENTUM
    incoming = center + 1
    drift = Q(49643, 49152)
    inverse_metric_bound = S_END
    elapsed = S_END - S_START
    incoming_low, incoming_high = horizontal_phase_bounds(mass, incoming)
    for transfer in (-2, -1, 1, 3):
        outgoing_low, outgoing_high = horizontal_phase_bounds(mass, incoming + transfer)
        error_low = outgoing_low - incoming_high - drift * transfer
        error_high = outgoing_high - incoming_low - drift * transfer
        bound = elapsed * inverse_metric_bound * abs(transfer) * (1 + Q(abs(transfer), 2)) / mass
        assert -bound <= error_low <= error_high <= bound

    print("Strict finite-mass phases, anisotropic Hessian and momentum-band bounds verified.")


if __name__ == "__main__":
    check_timelike_acoustic_pair()
    check_anisotropic_hessian()
    check_finite_differences_and_band()
