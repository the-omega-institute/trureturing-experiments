"""Replay finite transverse modes in the instantaneous energy frame.

Run with Python 3, NumPy and SciPy. The radiation fixtures use 1 <= eta <= 2.
"""

from math import cos, sin

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm


START, END = 1.0, 2.0
DIVERGENCE_COEFFICIENT, COUPLING, MASS = 0.70, 0.65, 0.90
IDENTITY = np.eye(2)
ZERO = np.zeros((2, 2))
J = np.diag([1, 1, -1, -1])
CANONICAL_FORM = np.block([[ZERO, IDENTITY], [-IDENTITY, ZERO]])
NAMBU_FRAME = np.block([[IDENTITY, IDENTITY], [-1j * IDENTITY, 1j * IDENTITY]]) / np.sqrt(2)


def real_hessian(eta, frequencies):
    affine = np.array([[-DIVERGENCE_COEFFICIENT / eta, COUPLING * eta], [0, 0]])
    potential = frequencies**2 + np.array([DIVERGENCE_COEFFICIENT / eta**2, MASS**2 * eta**2])
    roots = np.sqrt(frequencies)
    position = (np.diag(potential) + affine.T @ affine) / np.outer(roots, roots)
    coupling = roots[:, None] * affine / roots[None, :]
    return np.block([[position, -coupling.T], [-coupling, np.diag(frequencies)]])


def nambu_hessian(eta, frequencies):
    return NAMBU_FRAME.conj().T @ real_hessian(eta, frequencies) @ NAMBU_FRAME


def ground_frame(eta, frequencies):
    hessian = nambu_hessian(eta, frequencies)
    eigenvalues, basis = np.linalg.eigh(hessian)
    assert min(eigenvalues) > 0
    root = (basis * np.sqrt(eigenvalues)) @ basis.conj().T
    signs, vectors = np.linalg.eigh(root @ J @ root)
    assert signs[1] < 0 < signs[2]
    negative = np.linalg.solve(root, vectors[:, :2])
    graph = np.linalg.solve(negative[2:].T, negative[:2].T).T
    assert np.linalg.norm(graph - graph.T) < 1e-12

    values, basis = np.linalg.eigh(IDENTITY - graph @ graph.conj().T)
    assert min(values) > 0
    linear = (basis / np.sqrt(values)) @ basis.conj().T
    pairing = linear @ graph
    frame = np.block([[linear, pairing], [pairing.conj(), linear.conj()]])
    matched = frame.conj().T @ hessian @ frame
    assert np.linalg.norm(matched[:2, 2:]) < 3e-11
    assert np.linalg.norm(frame.conj().T @ J @ frame - J) < 1e-12
    return frame


def evolve(rhs, tolerance, dtype):
    start = np.eye(4, dtype=dtype).ravel()
    result = solve_ivp(rhs, (START, END), start, method="DOP853", rtol=tolerance, atol=tolerance / 10)
    assert result.success
    return result.y[:, -1].reshape(4, 4)


def interaction_evolution(frequencies, tolerance):
    phases = np.concatenate((frequencies, -frequencies))

    def rhs(eta, state):
        rotation = np.exp(-1j * (eta - START) * phases)
        perturbation = J @ nambu_hessian(eta, frequencies) - np.diag(phases)
        generator = -1j * rotation.conj()[:, None] * perturbation * rotation[None, :]
        return (generator @ state.reshape(4, 4)).ravel()

    state = evolve(rhs, tolerance, complex)
    return np.exp(-1j * (END - START) * phases)[:, None] * state


def direct_evolution(frequencies):
    # Solve in real canonical coordinates as an independent integration check.
    def rhs(eta, state):
        return (CANONICAL_FORM @ real_hessian(eta, frequencies) @ state.reshape(4, 4)).ravel()

    flow = evolve(rhs, 2e-13, float)
    return NAMBU_FRAME.conj().T @ flow @ NAMBU_FRAME


def endpoint_weight(eta, speeds):
    c_a, c_y = speeds
    cross = COUPLING * np.sqrt(c_a / c_y) / (2 * (c_a + c_y)**2)
    return np.array([[DIVERGENCE_COEFFICIENT / (4 * c_a**2 * eta**2), cross], [cross, 0]])


def leading_unitary(radius, speeds, with_rotation):
    rotation = IDENTITY
    if with_rotation and speeds[0] == speeds[1]:
        angle = COUPLING * (END**2 - START**2) / 4
        rotation = np.array([[cos(angle), -sin(angle)], [sin(angle), cos(angle)]])
    return np.exp(-1j * radius * speeds * (END - START))[:, None] * rotation


def check_speeds(speeds):
    initial_weight = endpoint_weight(START, speeds)
    final_weight = endpoint_weight(END, speeds)
    lower_bound = np.linalg.norm(initial_weight) - np.linalg.norm(final_weight)
    assert lower_bound > 0
    errors = []
    print(f"speeds={tuple(float(speed) for speed in speeds)}")
    for radius in (16, 32, 64, 128, 256):
        frequencies = radius * speeds
        initial = ground_frame(START, frequencies)
        final = ground_frame(END, frequencies)
        coarse = np.linalg.solve(final, interaction_evolution(frequencies, 1e-10) @ initial)
        transfer = np.linalg.solve(final, interaction_evolution(frequencies, 5e-13) @ initial)
        symplectic_error = np.linalg.norm(transfer.conj().T @ J @ transfer - J)
        assert symplectic_error < 1e-10
        refinement = radius**3 * np.linalg.norm((transfer - coarse)[:2, 2:])
        assert refinement < 1e-4

        unitary = leading_unitary(radius, speeds, with_rotation=True)
        prediction = unitary @ initial_weight - final_weight @ unitary.conj()
        observed = radius**2 * transfer[:2, 2:]
        error = np.linalg.norm(observed - prediction)
        errors.append(error)
        assert np.linalg.norm(prediction) >= lower_bound - 1e-14
        assert np.linalg.norm(observed) >= lower_bound / 2
        assert np.linalg.norm(transfer[:2, :2] - unitary) < 6 / radius

        # S_corrected = S_instantaneous exp(-W_off / r^2) at each endpoint.
        start_off = np.block([[ZERO, initial_weight], [initial_weight, ZERO]]) / radius**2
        end_off = np.block([[ZERO, final_weight], [final_weight, ZERO]]) / radius**2
        corrected = expm(end_off) @ transfer @ expm(-start_off)
        corrected_scaled = radius**3 * np.linalg.norm(corrected[:2, 2:])
        assert np.linalg.norm(corrected.conj().T @ J @ corrected - J) < 1e-10
        assert corrected_scaled < 4
        print(
            f"r={radius:3d} r^2 |beta|={np.linalg.norm(observed):.8f} "
            f"prediction={np.linalg.norm(prediction):.8f} "
            f"matrix error={error:.3g} r^3 |beta_corrected|={corrected_scaled:.6g} "
            f"refinement={refinement:.2g}"
        )

        if radius == 256:
            independent = np.linalg.solve(final, direct_evolution(frequencies) @ initial)
            discrepancy = radius**3 * np.linalg.norm((independent - transfer)[:2, 2:])
            assert discrepancy < 0.001
            reversed_sign = expm(-end_off) @ transfer @ expm(start_off)
            reverse_error = radius**2 * np.linalg.norm(reversed_sign[:2, 2:] - 2 * prediction / radius**2)
            assert reverse_error < 0.025
            print(f"direct real-flow discrepancy={discrepancy:.3g}, reversed-sign error={reverse_error:.3g}")
            if speeds[0] == speeds[1]:
                carrier = leading_unitary(radius, speeds, with_rotation=False)
                no_rotation = carrier @ initial_weight - final_weight @ carrier.conj()
                no_rotation_error = np.linalg.norm(observed - no_rotation)
                assert no_rotation_error > 0.1
                print(f"error omitting the common-speed rotation={no_rotation_error:.3g}")

    assert errors[-1] < 0.01 and errors[-1] < errors[0] / 5


if __name__ == "__main__":
    check_speeds(np.array([0.57, 0.81]))
    check_speeds(np.array([0.72, 0.72]))
