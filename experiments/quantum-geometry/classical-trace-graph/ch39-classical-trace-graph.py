"""Finite Fourier collocation of the nonconstant marked radiation scalar row."""

from math import pi

import numpy as np


def radiation_energy(mass_density, signed_momentum):
    # Work on the subluminal branch connected to zero signed momentum.
    target = 3 * signed_momentum / (4 * mass_density)
    velocity = target.copy()
    assert np.max(np.abs(velocity)) < 0.3
    for _ in range(6):
        gap = 1 - velocity**2
        residual = velocity / np.cbrt(gap) - target
        derivative = (1 - velocity**2 / 3) / gap**(4 / 3)
        velocity -= residual / derivative
    gap = 1 - velocity**2
    assert np.max(np.abs(velocity / np.cbrt(gap) - target)) < 1e-13
    energy = mass_density * (1 + velocity**2 / 3) / np.cbrt(gap)
    return energy, velocity


def metric_data(points, epsilon):
    phi = epsilon * np.cos(points)
    phi_first = -epsilon * np.sin(points)
    phi_second = -phi
    curvature = np.exp(-2 * phi) * (-4 * phi_second - 2 * phi_first**2)
    return phi, phi_first, curvature


def scalar_row(tau, tau_first, points, epsilon):
    phi, _, curvature = metric_data(points, epsilon)
    mass_density = 3 * np.exp(-4 * phi)
    momentum_scale = (2 / 3) * np.exp(-phi)
    energy, velocity = radiation_energy(mass_density, momentum_scale * tau_first)
    residual = -tau**2 / 3 - curvature / 2 + energy
    return residual, velocity, momentum_scale


def solve_collocation(epsilon, radius):
    count = 2 * radius + 1
    points = 2 * pi * np.arange(count) / count
    frequencies = np.rint(np.fft.fftfreq(count) * count).astype(int)
    differentiation = np.fft.ifft(
        1j * frequencies[:, None] * np.fft.fft(np.eye(count), axis=0), axis=0
    ).real
    tau = -3 + 7 * epsilon * np.cos(points)
    for _ in range(12):
        residual, velocity, momentum_scale = scalar_row(
            tau, differentiation @ tau, points, epsilon
        )
        if np.max(np.abs(residual)) < 2e-13:
            break
        # Radiation Legendre duality gives dE/dp = v for signed momentum p.
        jacobian = np.diag(-2 * tau / 3) + (velocity * momentum_scale)[:, None] * differentiation
        tau -= np.linalg.solve(jacobian, residual)
    assert np.max(np.abs(residual)) < 2e-13
    return frequencies, np.fft.fft(tau) / count


def evaluate(frequencies, coefficients, points):
    phases = np.exp(1j * np.outer(points, frequencies))
    values = phases @ coefficients
    derivatives = phases @ (1j * frequencies * coefficients)
    assert np.max(np.abs(values.imag)) < 1e-13
    assert np.max(np.abs(derivatives.imag)) < 1e-13
    return values.real, derivatives.real


def check_momentum_row(tau, tau_first, points, epsilon):
    phi, phi_first, _ = metric_data(points, epsilon)
    volume = np.exp(3 * phi)
    trace_density = volume * tau
    trace_density_first = volume * (tau_first + 3 * phi_first * tau)
    # Evaluate the metric cotangent generator and the volume-divided form.
    canonical = 2 * phi_first * trace_density - (2 / 3) * trace_density_first
    expected = -(2 / 3) * volume * tau_first
    assert np.max(np.abs(canonical - expected)) < 1e-13
    return np.max(np.abs(expected))


def check_refinement(points):
    epsilon = 0.04
    residuals, traces = [], []
    for radius in (4, 8, 16, 32):
        frequencies, coefficients = solve_collocation(epsilon, radius)
        tau, tau_first = evaluate(frequencies, coefficients, points)
        residual, velocity, _ = scalar_row(tau, tau_first, points, epsilon)
        residual_norm = np.max(np.abs(residual))
        residuals.append(residual_norm)
        traces.append(tau)
        assert np.max(tau) < 0 and np.max(np.abs(velocity)) < 0.3
        print(f"radius={radius:2d}, dense scalar residual={residual_norm:.8g}")
    assert residuals[1] < residuals[0] / 10
    assert residuals[2] < residuals[1] / 10
    assert residuals[-1] < 1e-10
    refinement = [np.max(np.abs(left - right)) for left, right in zip(traces, traces[1:])]
    assert refinement[-1] < 1e-10
    momentum_norm = check_momentum_row(tau, tau_first, points, epsilon)
    assert np.ptp(tau) > 0.1 and momentum_norm > 0.05
    print(f"trace interval [{np.min(tau):.8g}, {np.max(tau):.8g}], "
          f"coordinate momentum density sup norm={momentum_norm:.8g}, final refinement={refinement[-1]:.8g}")


def check_linear_response(points):
    errors = []
    for epsilon in (0.02, 0.01, 0.005, 0.0025):
        frequencies, coefficients = solve_collocation(epsilon, 32)
        tau, _ = evaluate(frequencies, coefficients, points)
        errors.append(np.max(np.abs(tau - (-3 + 7 * epsilon * np.cos(points)))))
    assert all(3.5 < large / small < 4.5 for large, small in zip(errors, errors[1:]))
    assert abs(2 * coefficients[frequencies == 1][0].real / epsilon - 7) < 0.01
    print("deviation from the linear trace profile", ", ".join(f"{error:.8g}" for error in errors))


if __name__ == "__main__":
    dense_count = 2048
    dense_points = 2 * pi * (np.arange(dense_count) + 0.5) / dense_count
    check_refinement(dense_points)
    check_linear_response(dense_points)
