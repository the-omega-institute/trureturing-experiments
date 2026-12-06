"""Exact inversion of null shear from four scalar clock readings."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


prior = run_path(str(
    Path(__file__).resolve().parent.parent / "null-holonomy-clock" / "ch39-null-holonomy-clock.py"
))
Gaussian = prior["Gaussian"]
hermitian = prior["hermitian"]
check_return = prior["check_return"]
multiply = prior["multiply"]
shear = prior["shear"]

ZERO = Gaussian()
ONE = Gaussian(Q(1))
MINUS_ONE = Gaussian(Q(-1))
IMAGINARY_ONE = Gaussian(Q(0), Q(1))
REFERENCES = (ZERO, ONE, MINUS_ONE, IMAGINARY_ONE)


def measure(shear_amplitude, calibration, references):
    return tuple(calibration * (shear_amplitude + reference).norm_squared()
                 for reference in references)


def distortion_to_reading(distortion):
    distortion = max(distortion, 0)
    return distortion**2 / (1 + distortion)


def coefficients(readings):
    origin, positive, negative, imaginary = readings
    average = (positive + negative) / 2
    calibration = average - origin
    scaled_shear = Gaussian((positive - negative) / 4, (imaginary - average) / 2)
    return calibration, scaled_shear


def reconstruct(readings, minimum_calibration):
    """Apply the uniform-error reconstruction, using the origin for large shear."""
    calibration, scaled_shear = coefficients(readings)
    assert minimum_calibration > 0 and calibration > 0
    scaled_norm_squared = scaled_shear.norm_squared()
    if scaled_norm_squared <= minimum_calibration**2:
        return scaled_shear.scale(1 / calibration), calibration
    return scaled_shear.scale(readings[0] / scaled_norm_squared), calibration


def verify_clock(shear_amplitude, calibration, references):
    # A positive diagonal clock with h00²/det(h) equal to the chosen calibration.
    clock = hermitian(Q(1), ZERO, 1 / calibration)
    readings = measure(shear_amplitude, calibration, references)
    for reference, reading in zip(references, readings):
        assert multiply(shear(shear_amplitude), shear(reference)) == shear(
            shear_amplitude + reference
        )
        assert check_return(clock, shear_amplitude + reference, 1)[0] == reading
    return readings


def verify_ambiguity():
    upper = Gaussian(Q(-1, 2), Q(1, 2))
    lower = upper.conjugate()
    inside = Gaussian(Q(-1, 2))
    collinear = (ZERO, ONE, MINUS_ONE)
    noncollinear = (ZERO, ONE, IMAGINARY_ONE)
    assert verify_clock(upper, Q(2), collinear) == verify_clock(lower, Q(2), collinear)
    assert verify_clock(upper, Q(2), noncollinear) == verify_clock(inside, Q(4), noncollinear)

    for amplitude, calibration, expected in (
        (upper, Q(2), (1, 1, 5, 5)),
        (lower, Q(2), (1, 1, 5, 1)),
        (inside, Q(4), (1, 1, 9, 5)),
    ):
        readings = verify_clock(amplitude, calibration, REFERENCES)
        assert readings == expected
        assert reconstruct(readings, Q(1)) == (amplitude, calibration)

    # Independently reproduce the inversion in the circle through 0, -1, -i.
    center = Gaussian(Q(-1, 2), Q(-1, 2))
    radius_squared = Q(1, 2)
    scale = radius_squared / (upper - center).norm_squared()
    assert inside == center + (upper - center).scale(scale)
    assert Q(4) == Q(2) / scale

    # Here the distortion itself is rational as well as the transformed scalar.
    distortion = Q(3)
    benchmark = verify_clock(Gaussian(Q(3, 2)), Q(1), (ZERO,))
    assert benchmark == (distortion_to_reading(distortion),)

    print("Collinear probes agree for opposite phases with the same calibration.")
    print("Noncollinear probes agree for two clock calibrations, 2 and 4.")
    print("For references 0, 1, -1, i the colliding pairs give (1,1,5,5), (1,1,5,1) and (1,1,9,5).")


def verify_stability():
    minimum_calibration = Q(1)
    error = Q(1, 100)
    for distortion, noise in product((Q(0), Q(3), Q(100)), (-error, error)):
        assert abs(
            distortion_to_reading(distortion + noise) - distortion_to_reading(distortion)
        ) <= error

    cases = 0
    small_estimates = large_estimates = 0
    for amplitude, calibration in product(
        (ZERO, Gaussian(Q(1)), Gaussian(Q(-2, 7), Q(4, 9)),
         Gaussian(Q(3, 2), Q(7, 5)), Gaussian(Q(10**6), Q(-10**6))),
        (minimum_calibration, Q(3, 2)),
    ):
        readings = measure(amplitude, calibration, REFERENCES)
        for errors in product((-error, Q(0), error), repeat=len(REFERENCES)):
            noisy = tuple(value + noise for value, noise in zip(readings, errors))
            measured_calibration, scaled_shear = coefficients(noisy)
            assert abs(measured_calibration - calibration) <= 2 * error
            assert (scaled_shear - amplitude.scale(calibration)).norm_squared() <= Q(5, 4) * error**2
            estimated_shear, estimated_calibration = reconstruct(noisy, minimum_calibration)
            assert estimated_calibration == measured_calibration
            assert (estimated_shear - amplitude).norm_squared() <= (9 * error / minimum_calibration)**2
            if scaled_shear.norm_squared() <= minimum_calibration**2:
                small_estimates += 1
            else:
                large_estimates += 1
            cases += 1
    assert small_estimates > 0 and large_estimates > 0
    print(f"Exact bounded-error cases passed: {cases} ({small_estimates} small, {large_estimates} large).")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled.")
    verify_ambiguity()
    verify_stability()
