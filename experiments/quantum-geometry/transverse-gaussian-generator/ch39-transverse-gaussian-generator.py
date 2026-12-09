"""Check Gaussian generator thresholds and the rotating transverse graph.

Run with Python 3, NumPy and SciPy. Lattice multiplicities are exact integer
counts. The dynamical comparison uses finitely many modes of the radiation model.
"""

from itertools import product
from math import log, log2, pi
from struct import pack_into

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm


DIVERGENCE_COEFFICIENT, COUPLING, MASS = 0.70, 0.65, 0.90
IDENTITY = np.eye(2)
ZERO = np.zeros((2, 2))
CANONICAL_FORM = np.block([[ZERO, IDENTITY], [-IDENTITY, ZERO]])
J = np.diag([1, 1, -1, -1])
NAMBU_FRAME = np.block([[IDENTITY, IDENTITY], [-1j * IDENTITY, 1j * IDENTITY]]) / np.sqrt(2)


def lattice_shells(radius):
    # Store the one-coordinate polynomial in base 2^32. Each coefficient of
    # its cube is at most the full cube count, so multiplication has no carries.
    assert (2 * radius + 1)**3 < 2**32
    axis = bytearray(4 * (radius**2 + 1))
    pack_into("<I", axis, 0, 1)
    for coordinate in range(1, radius + 1):
        pack_into("<I", axis, 4 * coordinate**2, 2)
    packed = int.from_bytes(axis, "little")**3
    counts = np.frombuffer(packed.to_bytes(4 * (3 * radius**2 + 1), "little"), dtype="<u4")
    assert int(counts.sum()) == (2 * radius + 1)**3
    small = np.zeros(17, dtype=np.uint32)
    for point in product(range(-4, 5), repeat=3):
        square = sum(coordinate**2 for coordinate in point)
        if square <= 16:
            small[square] += 1
    np.testing.assert_array_equal(counts[:17], small)
    return counts[:radius**2 + 1]


def shell_coefficient(exponent):
    integral = (1 - 2**(-exponent)) / exponent if exponent else log(2)
    return 4 * pi * integral


def check_weighted_gaussians():
    radii = (16, 32, 64, 128, 256)
    counts = lattice_shells(radii[-1])[1:]
    lengths = np.sqrt(np.arange(1, radii[-1]**2 + 1))
    speeds = np.array([0.57, 0.81])
    strength = 0.4
    for power in (2, 2.25, 2.5, 3):
        graph_squared = strength**2 * lengths**(-2 * power)
        assert max(graph_squared) < 1
        occupation = graph_squared / (1 - graph_squared)
        # Include two transverse polarizations. The opposite-momentum pairs
        # give the same occupation moments in the real sine/cosine basis.
        form = 2 * speeds.sum() * counts * lengths * occupation
        variance = 4 * np.sum(speeds**2) * counts * lengths**2 * occupation * (1 + occupation)
        graph_form = 2 * speeds.sum() * counts * lengths * graph_squared
        graph_generator = 8 * np.sum(speeds**2) * counts * lengths**2 * graph_squared
        assert np.all(form >= graph_form)
        assert np.all(2 * variance >= graph_generator)

        increments = []
        previous = 8
        for radius in radii:
            shell = slice(previous**2, radius**2)
            increments.append((form[shell].sum(), variance[shell].sum()))
            previous = radius
        last, previous = np.array(increments[-1]), np.array(increments[-2])
        slopes = [log2(a / b) for a, b in zip(last, previous)]
        form_power, generator_power = 4 - 2 * power, 5 - 2 * power
        np.testing.assert_allclose(slopes, (form_power, generator_power), atol=0.015, rtol=0)
        expected = strength**2 * np.array([
            2 * speeds.sum() * shell_coefficient(form_power) * radii[-1]**form_power,
            4 * np.sum(speeds**2) * shell_coefficient(generator_power) * radii[-1]**generator_power,
        ])
        np.testing.assert_allclose(last, expected, rtol=0.01)
        print(
            f"p={power:g}, form annulus log2 ratio={slopes[0]:+.6f}, "
            f"generator variance log2 ratio={slopes[1]:+.6f}"
        )


def hessian(eta, frequencies):
    affine = np.array([[-DIVERGENCE_COEFFICIENT / eta, COUPLING * eta], [0, 0]])
    potential = frequencies**2 + np.array([DIVERGENCE_COEFFICIENT / eta**2, MASS**2 * eta**2])
    roots = np.sqrt(frequencies)
    qq = (np.diag(potential) + affine.T @ affine) / np.outer(roots, roots)
    cross = roots[:, None] * affine / roots[None, :]
    return np.block([[qq, -cross.T], [-cross, np.diag(frequencies)]])


def instantaneous_frame(eta, frequencies):
    energy = NAMBU_FRAME.conj().T @ hessian(eta, frequencies) @ NAMBU_FRAME
    eigenvalues, vectors = np.linalg.eig(J @ energy)
    assert np.max(np.abs(eigenvalues.imag)) < 1e-10
    negative = vectors[:, eigenvalues.real < 0]
    assert negative.shape == (4, 2)
    graph = np.linalg.solve(negative[2:, :].T, negative[:2, :].T).T
    assert np.linalg.norm(graph - graph.T) < 1e-12
    values, basis = np.linalg.eigh(IDENTITY - graph @ graph.conj().T)
    assert values[0] > 0
    number = (basis / np.sqrt(values)) @ basis.conj().T
    pair = number @ graph
    frame = np.block([[number, pair], [pair.conj(), number.conj()]])
    assert np.linalg.norm(frame.conj().T @ J @ frame - J) < 1e-12
    assert np.linalg.norm((frame.conj().T @ energy @ frame)[:2, 2:]) < 1e-10
    return frame


def endpoint_weight(eta, speeds):
    c_a, c_y = speeds
    cross = COUPLING * np.sqrt(c_a / c_y) / (2 * (c_a + c_y)**2)
    return np.array([[DIVERGENCE_COEFFICIENT / (4 * c_a**2 * eta**2), cross], [cross, 0]])


def right_quotient(numerator, denominator):
    return np.linalg.solve(denominator.T, numerator.T).T


def graph_of(frame):
    return right_quotient(frame[:2, 2:], frame[2:, 2:])


def centered_derivative(function, time, step):
    return (
        function(time - 2 * step) - 8 * function(time - step)
        + 8 * function(time + step) - function(time + 2 * step)
    ) / (12 * step)


def check_mode_graphs(speeds):
    time = 1.35
    print(f"radiation graph at eta={time}, speeds={tuple(map(float, speeds))}")
    for radius in (16, 32, 64, 128):
        frequencies = radius * speeds

        def corrected(eta):
            weight = endpoint_weight(eta, speeds) / radius**2
            squeeze = np.block([[ZERO, weight], [weight, ZERO]])
            return instantaneous_frame(eta, frequencies) @ expm(-squeeze)

        initial_instantaneous = instantaneous_frame(1, frequencies)
        initial_graph = graph_of(np.linalg.solve(corrected(1), initial_instantaneous))
        leading_graph = endpoint_weight(1, speeds) / radius**2
        assert np.linalg.norm(initial_graph - leading_graph) * radius**6 < 0.1

        def real_rhs(eta, state):
            return (CANONICAL_FORM @ hessian(eta, frequencies) @ state.reshape(4, 4)).ravel()

        solution = solve_ivp(
            real_rhs, (1, time + 0.01), np.eye(4).ravel(), method="DOP853",
            dense_output=True, rtol=2e-13, atol=2e-14,
        )
        assert solution.success

        def flow(eta):
            canonical = solution.sol(eta).reshape(4, 4)
            return NAMBU_FRAME.conj().T @ canonical @ NAMBU_FRAME

        def evolving_graph(eta):
            return graph_of(np.linalg.solve(corrected(eta), flow(eta) @ initial_instantaneous))

        transfer = np.linalg.solve(corrected(time), flow(time) @ corrected(1))
        assert np.linalg.norm(transfer.conj().T @ J @ transfer - J) < 1e-10
        number, pair = transfer[:2, :2], transfer[:2, 2:]
        mobius = right_quotient(
            number @ initial_graph + pair, pair.conj() @ initial_graph + number.conj()
        )
        observed = evolving_graph(time)
        assert np.linalg.norm(observed - mobius) < 1e-12
        assert np.linalg.norm(observed - observed.T) < 1e-12
        assert np.linalg.norm(observed, ord=2) < 1
        assert radius**2 * np.linalg.norm(observed) < 4

        frame = corrected(time)
        flow_generator = NAMBU_FRAME.conj().T @ CANONICAL_FORM @ hessian(time, frequencies) @ NAMBU_FRAME
        generator = np.linalg.solve(
            frame, flow_generator @ frame - centered_derivative(corrected, time, 0.001)
        )
        number, pair = generator[:2, :2], generator[:2, 2:]
        assert np.linalg.norm(number + number.conj().T) < 1e-9
        number_rotation = number @ observed - observed @ number.conj()
        riccati_residual = pair - observed @ pair.conj() @ observed
        derivative = centered_derivative(evolving_graph, time, 2e-5)
        rotating_derivative = derivative - number_rotation
        residual_error = radius**2 * np.linalg.norm(rotating_derivative - riccati_residual)
        assert residual_error < 1e-4
        unrotated = radius * np.linalg.norm(derivative)
        rotated = radius**2 * np.linalg.norm(rotating_derivative)
        assert 0.05 < unrotated < 4
        assert rotated < 4
        print(
            f"r={radius:3d}, r |Z_dot|={unrotated:.8f}, "
            f"r^2 |Z_dot-number rotation|={rotated:.8f}, scaled Riccati error={residual_error:.3g}"
        )


if __name__ == "__main__":
    check_weighted_gaussians()
    for sound_speeds in (np.array([0.57, 0.81]), np.array([0.72, 0.72])):
        check_mode_graphs(sound_speeds)
