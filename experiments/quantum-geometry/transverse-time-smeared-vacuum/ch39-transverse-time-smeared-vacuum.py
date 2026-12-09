"""Compare smeared pair coefficients in two initial transverse vacua."""

from math import ceil
from pathlib import Path
from runpy import run_path

import numpy as np


PARENT = Path(__file__).absolute().parent.parent
SIBLING = PARENT / "transverse-time-transport" / "ch39-transverse-time-transport.py"
if not SIBLING.is_file():
    SIBLING = PARENT / f"ch39-{SIBLING.parent.name}" / SIBLING.name

TRANSPORT = run_path(str(SIBLING))
START, END = TRANSPORT["START"], TRANSPORT["END"]
DOUBLED_SIGN = TRANSPORT["SYMPLECTIC_SIGN"]
doubled_hamiltonian = TRANSPORT["doubled_hamiltonian"]
ground_frame = TRANSPORT["ground_frame"]
oscillator_frame = TRANSPORT["oscillator_frame"]
WINDOW_CENTER, WINDOW_HALF_WIDTH = 1.35, 0.25


def weight(eta):
    """Return the compact interior bump times the marked-density factor eta/2."""
    scaled = (eta - WINDOW_CENTER) / WINDOW_HALF_WIDTH
    if abs(scaled) >= 1:
        return 0.0
    return eta / 2 * np.exp(1 - 1 / (1 - scaled**2))


def window_integral():
    nodes, weights = np.polynomial.legendre.leggauss(96)
    values = [weight(WINDOW_CENTER + WINDOW_HALF_WIDTH * x) for x in nodes]
    return WINDOW_HALF_WIDTH * np.dot(weights, values)


def leading_graph_derivative(eta, speeds):
    affine_derivative = np.array([
        [TRANSPORT["DIVERGENCE_COEFFICIENT"] / eta**2, TRANSPORT["COUPLING"]],
        [0.0, 0.0],
    ])
    weighted = speeds[:, None] * affine_derivative
    speed_sums = speeds[:, None] + speeds[None, :]
    return 1j * (weighted + weighted.T) / (2 * speed_sums * np.sqrt(np.outer(speeds, speeds)))


def initial_correction(radius, speeds, graph_derivative):
    speed_sums = speeds[:, None] + speeds[None, :]
    pair = -1j * graph_derivative / (radius**2 * speed_sums)
    zero = np.zeros((2, 2))
    generator = np.block([[zero, pair], [pair.conj(), zero]])
    eigenvalues, basis = np.linalg.eigh(generator)
    correction = (basis * np.exp(-eigenvalues)) @ basis.conj().T
    assert np.linalg.norm(
        correction @ DOUBLED_SIGN @ correction.conj().T - DOUBLED_SIGN
    ) < 1e-12
    return correction


def sampled_forms(frequencies, reference, steps):
    phases = np.concatenate((frequencies, -frequencies))
    free = np.diag(phases)
    grid = np.linspace(START, END, 2 * steps + 1)
    generators = np.empty((len(grid), 4, 4), dtype=complex)
    observables = np.empty_like(generators)
    for index, eta in enumerate(grid):
        rotation = np.exp(-1j * (eta - START) * phases)
        rotated = rotation.conj()[:, None] * rotation[None, :]
        hamiltonian = doubled_hamiltonian(eta, frequencies, reference)
        generators[index] = -1j * rotated * (DOUBLED_SIGN @ hamiltonian - free)
        observables[index] = weight(eta) * rotated * hamiltonian
    return generators, observables


def smeared_form(frequencies, reference, initial_frame, steps):
    """Integrate the interaction picture and its pulled-back form with RK4."""
    generators, observables = sampled_forms(frequencies, reference, steps)
    frame = initial_frame.copy()
    integral = np.zeros((4, 4), dtype=complex)
    step = (END - START) / steps
    for index in range(0, 2 * steps, 2):
        first = generators[index] @ frame
        second_frame = frame + step * first / 2
        second = generators[index + 1] @ second_frame
        third_frame = frame + step * second / 2
        third = generators[index + 1] @ third_frame
        fourth_frame = frame + step * third
        fourth = generators[index + 2] @ fourth_frame

        mid = observables[index + 1]
        integral += step / 6 * (
            frame.conj().T @ observables[index] @ frame
            + 2 * (second_frame.conj().T @ mid @ second_frame)
            + 2 * (third_frame.conj().T @ mid @ third_frame)
            + fourth_frame.conj().T @ observables[index + 2] @ fourth_frame
        )
        frame += step / 6 * (first + 2 * second + 2 * third + fourth)
    assert np.linalg.norm(integral - integral.conj().T) < 1e-10
    return integral


def check_speeds(speeds, integrated_weight):
    derivative = leading_graph_derivative(START, speeds)
    predicted = -1j * integrated_weight * derivative
    predicted_norm = np.linalg.norm(predicted)
    assert predicted_norm > 0
    smearing_errors = []
    corrected_scaled_norms = []
    print(f"speeds={tuple(float(speed) for speed in speeds)}, leading norm={predicted_norm:.8g}")
    for radius in (16, 32, 64, 128, 256, 512):
        frequencies = radius * speeds
        reference = oscillator_frame(frequencies)
        frame, _ = ground_frame(doubled_hamiltonian(START, frequencies, reference))
        correction = initial_correction(radius, speeds, derivative)
        steps = ceil((END - START) * max(frequencies) / 0.025)
        coarse = smeared_form(frequencies, reference, frame, steps)
        refined = smeared_form(frequencies, reference, frame, 2 * steps)
        corrected_coarse = correction.conj().T @ coarse @ correction
        corrected = correction.conj().T @ refined @ correction

        uncorrected_pair = refined[:2, 2:]
        smearing_error = np.linalg.norm(radius * uncorrected_pair - predicted) / predicted_norm
        smearing_errors.append(smearing_error)
        corrected_scaled = radius**2 * np.linalg.norm(corrected[:2, 2:])
        corrected_scaled_norms.append(corrected_scaled)
        refinement_error = radius**2 * max(
            np.linalg.norm((refined - coarse)[:2, 2:]),
            np.linalg.norm((corrected - corrected_coarse)[:2, 2:]),
        )
        assert refinement_error < 0.002 * max(1, corrected_scaled)
        print(
            f"r={radius:3d} uncorrected rel.err={smearing_error:.6g} "
            f"r^2 corrected={corrected_scaled:.8g} r^2 refinement={refinement_error:.3g}"
        )

    assert all(later < earlier for earlier, later in zip(smearing_errors, smearing_errors[1:]))
    assert smearing_errors[-1] < 0.02
    assert max(corrected_scaled_norms) < 1
    assert corrected_scaled_norms[-1] / 512 < predicted_norm / 20


def main():
    integrated_weight = window_integral()
    print(f"integral of window times eta/2={integrated_weight:.10g}")
    for speeds in ((0.72, 0.72), (0.57, 0.81)):
        check_speeds(np.array(speeds), integrated_weight)


if __name__ == "__main__":
    main()
