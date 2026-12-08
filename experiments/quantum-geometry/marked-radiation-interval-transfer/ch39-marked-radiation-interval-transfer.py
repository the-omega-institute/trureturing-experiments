"""Endpoint-fixed transfer for a single projected marked radiation triad.

Run with Python 3, NumPy and SciPy. The numerical flow acts on the two-state
projection spanned by the normalized one-phonon and two-phonon states.
"""

from fractions import Fraction
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm, expm_frechet


SOUND_SPEED = 1 / sqrt(3)
PLANCK_MASS, RADIATION_SCALE = 1.1, 1.25
COORDINATE_VOLUME = (2 * pi)**3
CHART_LENGTH = 1 / (3 * PLANCK_MASS * SOUND_SPEED * RADIATION_SCALE)
IDENTITY = np.eye(2, dtype=complex)
ZERO = np.zeros_like(IDENTITY)


def common_prefactor(p, q):
    k = p + q
    frequencies_product = SOUND_SPEED**3 * k * p * q
    return (
        PLANCK_MASS**2 * RADIATION_SCALE**2 * CHART_LENGTH**3
        / (4 * SOUND_SPEED**2 * sqrt(2 * COORDINATE_VOLUME) * sqrt(frequencies_product))
    )


def ordered_snapshot(time, p, q):
    # The unsimplified frozen-time coefficient from the cubic trace graph.
    k, c = p + q, SOUND_SPEED
    expansion = 1 / time
    difference = k**2 - p * q
    bracket = (
        -4.5j * c**5 * k * p * q * difference
        - 5 * expansion * c**4 * (p**2 * q**2 + k**2 * (p**2 + q**2))
        + 1.5j * expansion**2 * c**3 * k * p * q
        + 4 * expansion**3 * c**2 * difference
    )
    return common_prefactor(p, q) * time**2 * bracket


def ordered_integral(start, end, p, q):
    k, c = p + q, SOUND_SPEED
    difference = k**2 - p * q
    inverse, constant = log(end / start), end - start
    linear, square = (end**2 - start**2) / 2, (end**3 - start**3) / 3
    real = c**2 * difference * (4 * inverse - 5 * c**2 * difference * linear)
    imaginary = 1.5 * c**3 * p * q * k * (constant - difference * square)
    return common_prefactor(p, q) * complex(real, imaginary)


def projected_hamiltonian(time, p, q):
    multiplicity = 2 / sqrt(1 + (p == q))
    element = multiplicity * ordered_snapshot(time, p, q)
    return np.array([[0, element], [element.conjugate(), 0]])


def integrate_flow(start, end, hamiltonian, tolerance=2e-13):
    def rhs(time, state):
        return (-1j * hamiltonian(time) @ state.reshape(2, 2)).ravel()

    solution = solve_ivp(
        rhs, (start, end), IDENTITY.ravel(), method="DOP853",
        rtol=tolerance, atol=tolerance / 10,
    )
    assert solution.success
    transfer = solution.y[:, -1].reshape(2, 2)
    np.testing.assert_allclose(transfer.conj().T @ transfer, IDENTITY, atol=5e-12, rtol=0)
    return transfer


def central_derivative(transfer, coupling):
    return (transfer(coupling) - transfer(-coupling)) / (2 * coupling)


def check_unequal_and_equal():
    for p, q, start, end in ((1, 1, .4, .9), (1, 2, .45, 1.1), (2, 3, .4, 1.35)):
        ordered = ordered_integral(start, end, p, q)
        integrated = complex(
            quad(lambda t: ordered_snapshot(t, p, q).real, start, end, epsabs=1e-13)[0],
            quad(lambda t: ordered_snapshot(t, p, q).imag, start, end, epsabs=1e-13)[0],
        )
        np.testing.assert_allclose(integrated, ordered, rtol=2e-14)
        element = (2 / sqrt(1 + (p == q))) * ordered
        expected = -1j * np.array([[0, element], [element.conjugate(), 0]])

        def transfer(coupling):
            return integrate_flow(start, end, lambda t: coupling * projected_hamiltonian(t, p, q))

        errors = []
        # Normalize the coupling step by the integrated generator scale.
        for step in (.24, .12, .06, .03, .015, .0075, .00375, .001875):
            readout = central_derivative(transfer, step / abs(element))
            errors.append(np.linalg.norm(readout - expected) / np.linalg.norm(expected))
        np.testing.assert_allclose(np.array(errors[-4:-1]) / errors[-3:], 4, rtol=.003)
        assert errors[-1] < 2e-6
        np.testing.assert_allclose(expected[1, 0], -1j * element.conjugate(), atol=0, rtol=0)
        print(f"Triad {p}+{q} centered two-state derivative, relative error {errors[-1]:.3g}.")


def check_cancellation():
    # With t1=2t0, I2/I0=(t1^2+t0*t1+t0^2)/3 exactly.
    ratio = Fraction(1, 7) * (4 + 2 + 1) / 3
    assert (2**2 - 1) * ratio == 1
    start, end = 1 / sqrt(7), 2 / sqrt(7)
    ordered = ordered_integral(start, end, 1, 1)
    expected_real = common_prefactor(1, 1) * (4 * log(2) - 15 / 14)
    assert expected_real > 0
    np.testing.assert_allclose(ordered, expected_real, rtol=2e-15)

    def transfer(coupling):
        return integrate_flow(start, end, lambda t: coupling * projected_hamiltonian(t, 1, 1))

    readout = central_derivative(transfer, .001)
    np.testing.assert_allclose(readout[1, 0], -1j * sqrt(2) * expected_real, rtol=2e-8)
    print(f"Equal-momentum cancellation gives real integrated A={expected_real:.11g}.")


def check_high_momenta():
    start, end = .4, 1.2
    interval_square = (end**3 - start**3) / 3
    interval_linear = (end**2 - start**2) / 2
    p, q = 1, 2
    k = p + q
    x = k**2 - p * q
    expected = common_prefactor(p, q) * np.array([
        -5 * SOUND_SPEED**4 * x**2 * interval_linear,
        -1.5 * SOUND_SPEED**3 * p * q * k * x * interval_square,
    ])
    for multiple in (16, 64, 256):
        integral = ordered_integral(start, end, multiple * p, multiple * q)
        measured = np.array([integral.real / multiple**2.5, integral.imag / multiple**3.5])
        np.testing.assert_allclose(measured, expected, rtol=2 / multiple**2)
    print("Integrated real and imaginary terms reproduce powers 5/2 and 7/2.")


def check_endpoint_gauge():
    start, end = .45, 1.1
    p, q = 1, 2
    element = 2 * ordered_integral(start, end, p, q)
    derivative = -1j * np.array([[0, element], [element.conjugate(), 0]])
    interior = np.array([[.22, -.3j], [.3j, -.41]])
    left = np.array([[.14, .31 + .2j], [.31 - .2j, -.38]])
    right = np.array([[-.42, -.24 + .37j], [-.24 - .37j, .18]])
    assert np.linalg.norm(left @ right - right @ left) > .1

    def base_flow(coupling):
        return integrate_flow(start, end, lambda t: coupling * projected_hamiltonian(t, p, q))

    for initial, final in ((ZERO, ZERO), (left, right)):
        def gauged_flow(coupling):
            def transformed(time):
                progress = (time - start) / (end - start)
                k = (1 - progress) * initial + progress * final + progress * (1 - progress) * interior
                k_dot = (final - initial + (1 - 2 * progress) * interior) / (end - start)
                frame, frame_dot = expm_frechet(1j * coupling * k, 1j * coupling * k_dot)
                h = coupling * projected_hamiltonian(time, p, q)
                return frame @ h @ frame.conj().T + 1j * frame_dot @ frame.conj().T

            return integrate_flow(start, end, transformed)

        for coupling in (.17, -.17):
            initial_frame = expm(1j * coupling * initial)
            final_frame = expm(1j * coupling * final)
            actual = gauged_flow(coupling)
            expected = final_frame @ base_flow(coupling) @ initial_frame.conj().T
            np.testing.assert_allclose(actual, expected, atol=2e-13, rtol=0)
            transported = final_frame.conj().T @ actual @ initial_frame
            np.testing.assert_allclose(transported, base_flow(coupling), atol=2e-13, rtol=0)
        measured = central_derivative(gauged_flow, 1e-4)
        expected = derivative + 1j * (final - initial)
        np.testing.assert_allclose(measured, expected, atol=4e-9, rtol=0)
    assert np.linalg.norm(right - left) > .5
    print("Identity endpoints preserve the finite transfer. Moving endpoints give the predicted boundary term.")


if __name__ == "__main__":
    check_unequal_and_equal()
    check_cancellation()
    check_high_momenta()
    check_endpoint_gauge()
