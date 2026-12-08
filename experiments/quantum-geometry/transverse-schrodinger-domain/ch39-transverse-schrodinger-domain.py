"""Finite checks of the corrected transverse Fock generator.

Run with Python 3, NumPy and SciPy. The lattice annuli use every mode in the
indicated finite shells. The occupation cutoff is used only for matrix elements
whose operator products stay within it.
"""

from math import sqrt

import numpy as np
from scipy.linalg import expm


DIVERGENCE_COEFFICIENT, COUPLING, MASS = 0.70, 0.65, 0.90
IDENTITY = np.eye(2)
ZERO = np.zeros((2, 2))
J = np.diag([1, 1, -1, -1])
NAMBU_FRAME = np.block([[IDENTITY, IDENTITY], [-1j * IDENTITY, 1j * IDENTITY]]) / sqrt(2)


def radiation_hessians(eta, frequencies):
    affine = np.array([[-DIVERGENCE_COEFFICIENT / eta, COUPLING * eta], [0, 0]])
    affine_dot = np.array([[DIVERGENCE_COEFFICIENT / eta**2, COUPLING], [0, 0]])
    potential = np.diag(frequencies**2 + [DIVERGENCE_COEFFICIENT / eta**2, MASS**2 * eta**2])
    potential_dot = np.diag([-2 * DIVERGENCE_COEFFICIENT / eta**3, 2 * MASS**2 * eta])
    roots = np.sqrt(frequencies)
    weights = np.outer(roots, roots)
    coupling_weights = roots[:, None] / roots[None, :]
    position = (potential + affine.T @ affine) / weights
    position_dot = (potential_dot + affine_dot.T @ affine + affine.T @ affine_dot) / weights
    coupling = coupling_weights * affine
    coupling_dot = coupling_weights * affine_dot
    real = np.block([[position, -coupling.T], [-coupling, np.diag(frequencies)]])
    real_dot = np.block([[position_dot, -coupling_dot.T], [-coupling_dot, ZERO]])
    return NAMBU_FRAME.conj().T @ real @ NAMBU_FRAME, NAMBU_FRAME.conj().T @ real_dot @ NAMBU_FRAME


def corrected_frame(eta, radius, speeds, energy):
    eigenvalues, vectors = np.linalg.eig(J @ energy)
    assert np.max(np.abs(eigenvalues.imag)) < 1e-10
    negative = vectors[:, eigenvalues.real < 0]
    assert negative.shape == (4, 2)
    graph = np.linalg.solve(negative[2:].T, negative[:2].T).T
    assert np.linalg.norm(graph - graph.T) < 1e-12
    values, basis = np.linalg.eigh(IDENTITY - graph @ graph.conj().T)
    assert values[0] > 0
    linear = (basis / np.sqrt(values)) @ basis.conj().T
    pairing = linear @ graph
    instantaneous = np.block([[linear, pairing], [pairing.conj(), linear.conj()]])
    assert np.linalg.norm((instantaneous.conj().T @ energy @ instantaneous)[:2, 2:]) < 1e-10

    c_a, c_y = speeds
    cross = COUPLING * sqrt(c_a / c_y) / (2 * (c_a + c_y)**2)
    weight = np.array([[DIVERGENCE_COEFFICIENT / (4 * c_a**2 * eta**2), cross], [cross, 0]])
    squeeze = np.block([[ZERO, weight], [weight, ZERO]]) / radius**2
    frame = instantaneous @ expm(-squeeze)
    assert np.linalg.norm(frame.conj().T @ J @ frame - J) < 1e-12
    return frame


def generator_and_derivative(eta, radius, speeds, step):
    frequencies = radius * speeds
    energy, energy_dot = radiation_hessians(eta, frequencies)
    frame = corrected_frame(eta, radius, speeds, energy)

    def frame_at(offset):
        moved = eta + offset * step
        return corrected_frame(moved, radius, speeds, radiation_hessians(moved, frequencies)[0])

    left2, left, right, right2 = [frame_at(offset) for offset in (-2, -1, 1, 2)]
    frame_dot = (left2 - 8 * left + 8 * right - right2) / (12 * step)
    frame_ddot = (-left2 + 16 * left - 30 * frame + 16 * right - right2) / (12 * step**2)
    original = -1j * J @ energy
    original_dot = -1j * J @ energy_dot
    generator = np.linalg.solve(frame, original @ frame - frame_dot)
    derivative = np.linalg.solve(
        frame, original_dot @ frame + original @ frame_dot - frame_ddot - frame_dot @ generator
    )
    return generator, derivative


def check_generator_estimates(speeds):
    print(f"corrected generator, speeds={tuple(map(float, speeds))}")
    for radius in (16, 32, 64, 128, 256):
        measurements = []
        disagreements = []
        principal = -1j * radius * np.diag(speeds)
        for eta in (1, 1.35, 2):
            generator, derivative = generator_and_derivative(eta, radius, speeds, 0.002)
            coarse_generator, coarse_derivative = generator_and_derivative(eta, radius, speeds, 0.004)
            pair = generator[:2, 2:]
            pair_dot = derivative[:2, 2:]
            number = generator[:2, :2] - principal
            number_dot = derivative[:2, :2]
            assert np.linalg.norm(pair - pair.T) < 1e-9
            assert np.linalg.norm(number + number.conj().T) < 1e-9
            assert np.linalg.norm(pair_dot - pair_dot.T) < 1e-7
            assert np.linalg.norm(number_dot + number_dot.conj().T) < 1e-7
            measurements.append((
                radius**2 * np.linalg.norm(pair),
                radius**2 * np.linalg.norm(pair_dot),
                np.linalg.norm(number, ord=2),
                np.linalg.norm(number_dot, ord=2),
            ))
            disagreements.append(max(
                radius**2 * np.linalg.norm((generator - coarse_generator)[:2, 2:]),
                radius**2 * np.linalg.norm((derivative - coarse_derivative)[:2, 2:]),
                np.linalg.norm((generator - coarse_generator)[:2, :2]),
                np.linalg.norm((derivative - coarse_derivative)[:2, :2]),
            ))
        maxima = np.max(measurements, axis=0)
        assert np.all(maxima < [4, 20, 2, 2])
        assert max(disagreements) < 2e-4
        print(
            f"r={radius:3d}, max r^2|E|={maxima[0]:.7f}, r^2|E_dot|={maxima[1]:.7f}, "
            f"|D|={maxima[2]:.7f}, |D_dot|={maxima[3]:.7f}, "
            f"derivative refinement={max(disagreements):.3g}"
        )


def check_lattice_annuli(speeds):
    cutoff = 32
    coordinate_squares = np.arange(-cutoff, cutoff + 1)**2
    squares = (
        coordinate_squares[:, None, None] + coordinate_squares[None, :, None]
        + coordinate_squares[None, None, :]
    )
    counts = np.bincount(squares.ravel())
    pair_proxies, number_proxies = [], []
    for lower in (4, 8, 16):
        pair_hs_squared = 0
        relative_number = 0
        for square in range(lower**2 + 1, (2 * lower)**2 + 1):
            if counts[square] == 0:
                continue
            radius = sqrt(square)
            generator, _ = generator_and_derivative(1.35, radius, speeds, 0.002)
            pair = generator[:2, 2:]
            number = generator[:2, :2] + 1j * radius * np.diag(speeds)
            pair_hs_squared += 2 * counts[square] * np.linalg.norm(pair)**2
            relative_number = max(relative_number, np.linalg.norm(number, ord=2) / (radius * min(speeds)))
        pair_proxy = sqrt(lower * pair_hs_squared)
        number_proxy = lower * relative_number
        pair_proxies.append(pair_proxy)
        number_proxies.append(number_proxy)
        print(
            f"annulus ({lower},{2 * lower}], sqrt(R) |E|_HS={pair_proxy:.7f}, "
            f"R max |D|/min(r c)={number_proxy:.7f}"
        )
    assert max(pair_proxies) / min(pair_proxies) < 1.3
    assert max(number_proxies) / min(number_proxies) < 1.8


def check_wick_sign():
    speeds = np.array([0.57, 0.81])
    generator, _ = generator_and_derivative(1.35, 16, speeds, 0.002)
    number, pair = generator[:2, :2], generator[:2, 2:]
    one_body = 1j * number
    wick_pair = 1j * pair

    cutoff = 5
    annihilate = np.diag(np.sqrt(np.arange(1, cutoff)), 1)
    unit = np.eye(cutoff)
    a = [np.kron(annihilate, unit), np.kron(unit, annihilate)]
    create = [operator.T for operator in a]
    hamiltonian = np.zeros((cutoff**2, cutoff**2), dtype=complex)
    for i, creation in enumerate(create):
        for j, annihilation in enumerate(a):
            hamiltonian += one_body[i, j] * (creation @ annihilation)
            hamiltonian += (
                wick_pair[i, j] * (creation @ create[j])
                + wick_pair[i, j].conjugate() * (a[i] @ annihilation)
            ) / 2
    assert np.linalg.norm(hamiltonian - hamiltonian.conj().T) < 1e-9

    # Acting on occupations at most one, both ordered products stay below the cutoff.
    for i, annihilation in enumerate(a):
        observed = 1j * (hamiltonian @ annihilation - annihilation @ hamiltonian)
        expected = sum(number[i, j] * a[j] + pair[i, j] * create[j] for j in range(2))
        np.testing.assert_allclose(observed[:, [0, 1, cutoff]], expected[:, [0, 1, cutoff]], atol=1e-11)

    vacuum_dot = -1j * hamiltonian[:, 0]
    expected = np.zeros(cutoff**2, dtype=complex)
    expected[2 * cutoff], expected[cutoff + 1], expected[2] = (
        pair[0, 0] / sqrt(2), pair[0, 1], pair[1, 1] / sqrt(2)
    )
    assert np.linalg.norm(expected) > 1e-3
    np.testing.assert_allclose(vacuum_dot, expected, atol=1e-11)
    print(f"low-occupation Wick commutator and vacuum derivative agree, |vacuum dot|={np.linalg.norm(vacuum_dot):.8f}")


if __name__ == "__main__":
    for sound_speeds in (np.array([0.57, 0.81]), np.array([0.72, 0.72])):
        check_generator_estimates(sound_speeds)
        check_lattice_annuli(sound_speeds)
    check_wick_sign()
