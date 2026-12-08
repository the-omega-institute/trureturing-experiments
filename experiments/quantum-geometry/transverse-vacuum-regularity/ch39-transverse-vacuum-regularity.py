"""Short-time transverse pair blocks and vacuum overlap on a cubic lattice.

Requires Python 3, NumPy and SciPy. Exact finite-mode Hamiltonians are evolved
near eta=1. The lattice sums use the frozen leading pair matrix at eta=1.
"""

from itertools import product
from math import expm1, pi, sin, sqrt

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.special import sici


DIVERGENCE_COEFFICIENT, COUPLING, MASS = 0.70, 0.65, 0.90
IDENTITY = np.eye(2)
ZERO = np.zeros((2, 2))
CANONICAL_FORM = np.block([[ZERO, IDENTITY], [-IDENTITY, ZERO]])
J = np.diag([1, 1, -1, -1])
NAMBU_FRAME = np.block([[IDENTITY, IDENTITY], [-1j * IDENTITY, 1j * IDENTITY]]) / sqrt(2)


def real_hessian(eta, frequencies):
    affine = np.array([[-DIVERGENCE_COEFFICIENT / eta, COUPLING * eta], [0, 0]])
    potential = frequencies**2 + np.array([DIVERGENCE_COEFFICIENT / eta**2, MASS**2 * eta**2])
    roots = np.sqrt(frequencies)
    position = (np.diag(potential) + affine.T @ affine) / np.outer(roots, roots)
    coupling = roots[:, None] * affine / roots[None, :]
    return np.block([[position, -coupling.T], [-coupling, np.diag(frequencies)]])


def energy_frame(eta, frequencies):
    hessian = NAMBU_FRAME.conj().T @ real_hessian(eta, frequencies) @ NAMBU_FRAME
    eigenvalues, basis = np.linalg.eigh(hessian)
    assert eigenvalues[0] > 0
    root = (basis * np.sqrt(eigenvalues)) @ basis.conj().T
    signs, eigenvectors = np.linalg.eigh(root @ J @ root)
    assert signs[1] < 0 < signs[2]
    negative = np.linalg.solve(root, eigenvectors[:, :2])
    graph = np.linalg.solve(negative[2:].T, negative[:2].T).T
    assert np.linalg.norm(graph - graph.T) < 1e-12

    values, basis = np.linalg.eigh(IDENTITY - graph @ graph.conj().T)
    assert values[0] > 0
    linear = (basis / np.sqrt(values)) @ basis.conj().T
    pairing = linear @ graph
    frame = np.block([[linear, pairing], [pairing.conj(), linear.conj()]])
    assert np.linalg.norm((frame.conj().T @ hessian @ frame)[:2, 2:]) < 5e-11
    assert np.linalg.norm(frame.conj().T @ J @ frame - J) < 1e-12
    return frame


def endpoint_weight(eta, speeds):
    c_a, c_y = speeds
    cross = COUPLING * sqrt(c_a / c_y) / (2 * (c_a + c_y)**2)
    return np.array([[DIVERGENCE_COEFFICIENT / (4 * c_a**2 * eta**2), cross], [cross, 0]])


def corrected_frame(eta, radius, speeds):
    weight = endpoint_weight(eta, speeds) / radius**2
    off_diagonal = np.block([[ZERO, weight], [weight, ZERO]])
    return energy_frame(eta, radius * speeds) @ expm(-off_diagonal)


def real_evolution(delta, frequencies, tolerance):
    def rhs(eta, state):
        flow = CANONICAL_FORM @ real_hessian(eta, frequencies)
        return (flow @ state.reshape(4, 4)).ravel()

    result = solve_ivp(
        rhs, (1, 1 + delta), np.eye(4).ravel(), rtol=tolerance, atol=tolerance / 10,
        method="DOP853",
    )
    assert result.success
    return NAMBU_FRAME.conj().T @ result.y[:, -1].reshape(4, 4) @ NAMBU_FRAME


def check_short_transfers(speeds):
    print(f"short transfers, speeds={tuple(map(float, speeds))}")
    weight = endpoint_weight(1, speeds)
    errors = []
    for denominator in (8, 16, 32, 64, 128):
        delta = 1 / denominator
        radius = denominator
        frequencies = radius * speeds
        initial = energy_frame(1, frequencies)
        final = energy_frame(1 + delta, frequencies)
        refined = np.linalg.solve(final, real_evolution(delta, frequencies, 2e-13) @ initial)
        coarse = np.linalg.solve(final, real_evolution(delta, frequencies, 2e-10) @ initial)
        assert np.linalg.norm(refined.conj().T @ J @ refined - J) < 1e-11
        refinement = radius**2 * np.linalg.norm((refined - coarse)[:2, 2:])
        assert refinement < 1e-6

        phase = np.exp(-1j * frequencies * delta)
        prediction = (phase[:, None] - phase.conj()[None, :]) * weight
        observed = radius**2 * refined[:2, 2:]
        error = np.linalg.norm(observed - prediction)
        errors.append(error)
        print(
            f"delta=1/{denominator:3d}, r delta=1, r^2 |beta|={np.linalg.norm(observed):.8f}, "
            f"matrix error={error:.4g}, integration refinement={refinement:.3g}"
        )
    assert all(right < left for left, right in zip(errors, errors[1:]))
    assert errors[-1] < 0.025 and errors[-1] < errors[0] / 8


def pair_generator(frame, frequencies, step):
    # Fourth-order centered derivative of the moving frame at eta=1.
    derivative = (
        frame(1 - 2 * step) - 8 * frame(1 - step)
        + 8 * frame(1 + step) - frame(1 + 2 * step)
    ) / (12 * step)
    basis = frame(1)
    flow = CANONICAL_FORM @ real_hessian(1, frequencies)
    flow = NAMBU_FRAME.conj().T @ flow @ NAMBU_FRAME
    return np.linalg.solve(basis, flow @ basis - derivative)[:2, 2:]


def check_generators(speeds):
    print(f"finite-mode pair generators at eta=1, speeds={tuple(map(float, speeds))}")
    for radius in (16, 32, 64, 128):
        frequencies = radius * speeds

        def instantaneous(eta):
            return energy_frame(eta, frequencies)

        def corrected(eta):
            return corrected_frame(eta, radius, speeds)

        raw = pair_generator(instantaneous, frequencies, 0.002)
        fixed = pair_generator(corrected, frequencies, 0.002)
        fine = pair_generator(corrected, frequencies, 0.001)
        refinement = radius**2 * np.linalg.norm(fine - fixed)
        assert refinement < 1e-5
        raw_scaled = radius * np.linalg.norm(raw)
        fixed_scaled = radius**2 * np.linalg.norm(fine)
        assert 0.1 < raw_scaled < 3
        assert fixed_scaled < 4
        print(
            f"r={radius:3d}, r |pair generator|={raw_scaled:.7f}, "
            f"r^2 |corrected generator|={fixed_scaled:.7f}, refinement={refinement:.3g}"
        )
        if radius == 16:
            delta = 1e-4
            transfer = np.linalg.solve(
                corrected(1 + delta), real_evolution(delta, frequencies, 2e-13) @ corrected(1)
            )
            assert np.linalg.norm(transfer[:2, 2:] / delta - fine) < 5e-6


def lattice_shell_counts(radius):
    axis = np.zeros(radius**2 + 1)
    axis[0] = 1
    axis[np.arange(1, radius + 1)**2] = 2
    transform_size = next_fast_len(3 * radius**2 + 1, real=True)
    cubic = irfft(rfft(axis, n=transform_size)**3, n=transform_size)
    rounded = np.rint(cubic)
    assert np.max(np.abs(cubic - rounded)) < 1e-6
    counts = rounded.astype(np.int64)
    assert counts.sum() == (2 * radius + 1)**3
    enumerated = np.zeros(17, dtype=np.int64)
    for point in product(range(-4, 5), repeat=3):
        square = sum(coordinate**2 for coordinate in point)
        if square <= 16:
            enumerated[square] += 1
    np.testing.assert_array_equal(counts[:17], enumerated)
    return counts[:radius**2 + 1]


def radial_tail(frequency, scaled_radius):
    sine_integral = sici(frequency * scaled_radius)[0]
    return (
        4 * sin(frequency * scaled_radius / 2)**2 / scaled_radius
        + 2 * frequency * (pi / 2 - sine_integral)
    )


def lattice_observables(delta, lengths, counts, speeds, weight):
    phases = np.exp(-1j * delta * lengths[:, None] * speeds[None, :])
    beta = (
        (phases[:, :, None] - phases.conj()[:, None, :])
        * weight[None, :, :] / lengths[:, None, None]**2
    )
    beta_squared = (np.abs(beta)**2).sum(axis=(1, 2))
    determinant = beta[:, 0, 0] * beta[:, 1, 1] - beta[:, 1, 0] * beta[:, 0, 1]
    log_determinant = np.log1p(beta_squared + np.abs(determinant)**2)
    singular_values = np.linalg.svd(beta[:8], compute_uv=False)
    np.testing.assert_allclose(
        log_determinant[:8], np.log1p(singular_values**2).sum(axis=1), rtol=2e-14,
    )
    # The count includes both lattice signs. Each point has two transverse polarizations.
    hs_squared = 2 * np.dot(counts, beta_squared)
    log_overlap = -0.5 * np.dot(counts, log_determinant)
    distance_squared = -2 * expm1(log_overlap)
    return hs_squared, distance_squared


def check_lattice(speeds, counts):
    weight = endpoint_weight(1, speeds)
    weight_squared = weight**2
    sums = speeds[:, None] + speeds[None, :]
    expected = 8 * pi**2 * np.sum(sums * weight_squared)
    for frequency in np.unique(sums):
        finite_integral = quad(
            lambda x: (2 * sin(frequency * x / 2) / x)**2 if x else frequency**2,
            0, 32, epsabs=1e-12, epsrel=1e-12,
        )[0]
        assert abs(finite_integral + radial_tail(frequency, 32) - pi * frequency) < 1e-11

    print(
        f"two-polarization lattice, speeds={tuple(map(float, speeds))}, "
        f"analytic coefficient={expected:.8f}"
    )
    coefficients = []
    distance_ratios = []
    ray_slopes_squared = []
    for denominator in (8, 16, 32, 64, 128):
        delta = 1 / denominator
        for cutoff in (256, 768):
            squares = np.flatnonzero(counts[1:cutoff**2 + 1]) + 1
            lengths = np.sqrt(squares)
            hs_squared, distance_squared = lattice_observables(
                delta, lengths, counts[squares], speeds, weight
            )
            tail = np.array([[radial_tail(a, delta * cutoff) for a in row] for row in sums])
            estimated = hs_squared / delta + 8 * pi * np.sum(weight_squared * tail)
            # Compare the estimated continuum tail with an elementary lattice tail envelope.
            cell_radius = sqrt(3) / 2
            lattice_envelope = (
                32 * pi * np.sum(weight_squared) * (1 + cell_radius / cutoff)**4
                / (delta * (cutoff - cell_radius))
            )
            assert 0 <= estimated - hs_squared / delta <= lattice_envelope
            assert 0 < distance_squared / hs_squared < 0.5
            print(
                f"delta=1/{denominator:2d}, R={cutoff:3d}, cutoff HS^2/delta={hs_squared / delta:.7f}, "
                f"with continuum tail={estimated:.7f}, distance^2/HS^2={distance_squared / hs_squared:.7f}"
            )
        coefficients.append(estimated)
        distance_ratios.append(distance_squared / hs_squared)
        ray_slopes_squared.append(distance_squared / delta**2)
    assert abs(coefficients[-1] - expected) / expected < 0.003
    assert abs(coefficients[-1] - expected) < abs(coefficients[0] - expected) / 4
    assert distance_ratios[-1] > 0.48 and distance_ratios[-1] > distance_ratios[0]
    assert ray_slopes_squared[-1] > 9 * ray_slopes_squared[0]


if __name__ == "__main__":
    shell_counts = lattice_shell_counts(768)
    for sound_speeds in (np.array([0.57, 0.81]), np.array([0.72, 0.72])):
        check_short_transfers(sound_speeds)
        check_generators(sound_speeds)
        check_lattice(sound_speeds, shell_counts)
