"""Compare fixed and dynamical identifications of transverse ground frames."""

from math import ceil

import numpy as np


START, END = 1.0, 1.7
DIVERGENCE_COEFFICIENT = 0.70
COUPLING = 0.65
MASS = 0.90
IDENTITY = np.eye(2)
SYMPLECTIC_SIGN = np.diag([1, 1, -1, -1])


def affine_matrix(eta):
    return np.array([
        [-DIVERGENCE_COEFFICIENT / eta, COUPLING * eta],
        [0.0, 0.0],
    ])


def oscillator_frame(frequencies):
    position = np.diag(1 / np.sqrt(2 * frequencies))
    momentum = np.diag(np.sqrt(frequencies / 2))
    return np.block([[position, position], [-1j * momentum, 1j * momentum]])


def doubled_hamiltonian(eta, frequencies, reference):
    affine = affine_matrix(eta)
    potential = np.diag(frequencies**2 + np.array([
        DIVERGENCE_COEFFICIENT / eta**2,
        MASS**2 * eta**2,
    ]))
    canonical = np.block([
        [potential + affine.T @ affine, -affine.T],
        [-affine, IDENTITY],
    ])
    return reference.conj().T @ canonical @ reference


def ground_frame(hamiltonian):
    assert np.linalg.eigvalsh(hamiltonian)[0] > 0
    frequencies, modes = np.linalg.eig(SYMPLECTIC_SIGN @ hamiltonian)
    assert np.max(np.abs(frequencies.imag)) < 1e-10
    negative = modes[:, frequencies.real < 0]
    assert negative.shape == (4, 2)
    graph = np.linalg.solve(negative[2:].T, negative[:2].T).T
    assert np.linalg.norm(graph - graph.T) < 1e-10

    normalization, basis = np.linalg.eigh(IDENTITY - graph @ graph.conj().T)
    linear = (basis / np.sqrt(normalization)) @ basis.conj().T
    pairing = linear @ graph
    frame = np.block([[linear, pairing], [pairing.conj(), linear.conj()]])
    matched = frame.conj().T @ hamiltonian @ frame
    assert np.linalg.norm(matched[:2, 2:]) < 1e-10
    assert np.linalg.norm(frame @ SYMPLECTIC_SIGN @ frame.conj().T - SYMPLECTIC_SIGN) < 1e-10
    return frame, graph


def leading_graph(eta, speeds):
    affine = affine_matrix(eta)
    weighted = speeds[:, None] * affine
    return 1j * (weighted + weighted.T) / (
        2 * (speeds[:, None] + speeds[None, :]) * np.sqrt(np.outer(speeds, speeds))
    )


def evolution(frequencies, reference, steps):
    """Integrate the interaction picture by classical fourth-order Runge–Kutta."""
    phases = np.concatenate((frequencies, -frequencies))
    free = np.diag(phases)

    # Sampling once at each endpoint or midpoint avoids repeating matrix assembly.
    time_grid = np.linspace(START, END, 2 * steps + 1)
    generators = []
    for eta in time_grid:
        rotation = np.exp(-1j * (eta - START) * phases)
        perturbation = SYMPLECTIC_SIGN @ doubled_hamiltonian(eta, frequencies, reference) - free
        generators.append(-1j * rotation.conj()[:, None] * perturbation * rotation[None, :])

    state = np.eye(4, dtype=complex)
    step = (END - START) / steps
    for left, middle, right in zip(generators[::2], generators[1::2], generators[2::2]):
        first = left @ state
        second = middle @ (state + step * first / 2)
        third = middle @ (state + step * second / 2)
        fourth = right @ (state + step * third)
        state += step * (first + 2 * second + 2 * third + fourth) / 6
    return np.exp(-1j * (END - START) * phases)[:, None] * state


def check_speeds(speeds):
    predicted = leading_graph(START, speeds) - leading_graph(END, speeds)
    assert np.linalg.norm(predicted) > 0
    fixed_errors = []
    transported_scaled = []
    print(f"speeds={tuple(float(speed) for speed in speeds)}")
    for radius in (16, 32, 64, 128, 256, 512):
        frequencies = radius * speeds
        reference = oscillator_frame(frequencies)
        start, graph_start = ground_frame(doubled_hamiltonian(START, frequencies, reference))
        end, graph_end = ground_frame(doubled_hamiltonian(END, frequencies, reference))
        fixed = np.linalg.solve(end, start)[:2, 2:]
        fixed_error = np.linalg.norm(radius * fixed - predicted) / np.linalg.norm(predicted)
        fixed_errors.append(fixed_error)
        assert np.linalg.norm(fixed - (graph_start - graph_end)) < 2 / radius**3

        steps = ceil((END - START) * max(frequencies) / 0.08)
        coarse = np.linalg.solve(end, evolution(frequencies, reference, steps) @ start)
        refined = np.linalg.solve(end, evolution(frequencies, reference, 2 * steps) @ start)
        transported = np.linalg.norm(refined[:2, 2:])
        refinement = np.linalg.norm((refined - coarse)[:2, 2:]) * radius**2
        transported_scaled.append(transported * radius**2)
        assert refinement < 0.002 * max(1, transported_scaled[-1])
        assert np.linalg.norm(
            refined @ SYMPLECTIC_SIGN @ refined.conj().T - SYMPLECTIC_SIGN
        ) < 2e-8
        print(
            f"r={radius:3d} fixed rel.err={fixed_error:.6g} "
            f"r^2 transported={transported_scaled[-1]:.8g} "
            f"r^2 refinement={refinement:.3g}"
        )

    assert all(later < earlier for earlier, later in zip(fixed_errors, fixed_errors[1:]))
    assert fixed_errors[-1] < 0.01
    assert max(transported_scaled) < 4
    assert transported_scaled[-1] / 512 < np.linalg.norm(predicted) / 20


def main():
    for speeds in ((0.72, 0.72), (0.57, 0.81)):
        check_speeds(np.array(speeds))


if __name__ == "__main__":
    main()
