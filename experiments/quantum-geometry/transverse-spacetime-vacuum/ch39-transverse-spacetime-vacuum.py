"""Check the signed smeared transverse pair for one spatial harmonic."""

from math import ceil
from pathlib import Path
from runpy import run_path

import numpy as np


PARENT = Path(__file__).absolute().parent.parent
SIBLING = PARENT / "transverse-time-smeared-vacuum"
if not SIBLING.is_dir():
    SIBLING = PARENT / f"ch39-{SIBLING.name}"
SMEARING = run_path(str(SIBLING / "ch39-transverse-time-smeared-vacuum.py"))
START, END = SMEARING["START"], SMEARING["END"]
DOUBLED_SIGN = SMEARING["DOUBLED_SIGN"]
doubled_hamiltonian = SMEARING["doubled_hamiltonian"]
ground_frame = SMEARING["ground_frame"]
oscillator_frame = SMEARING["oscillator_frame"]
initial_correction = SMEARING["initial_correction"]
leading_graph_derivative = SMEARING["leading_graph_derivative"]
weight = SMEARING["weight"]
TRANSFER = np.array([1, 0, 0])


def pair_prediction(speeds, direction):
    """Average the two number-block phases against the same time window."""
    nodes, weights = np.polynomial.legendre.leggauss(96)
    center, half_width = SMEARING["WINDOW_CENTER"], SMEARING["WINDOW_HALF_WIDTH"]
    times = center + half_width * nodes
    quadrature = half_width * weights * np.array([weight(eta) for eta in times])
    axial = direction @ TRANSFER
    arguments = axial * speeds
    positive = np.exp(1j * np.outer(arguments, times - START)) @ quadrature
    negative = positive.conj()
    phase_average = (
        (speeds * positive)[:, None] + (speeds * negative)[None, :]
    ) / (speeds[:, None] + speeds[None, :])
    return -1j * leading_graph_derivative(START, speeds) * phase_average


def sampled_forms(k, j, speeds, references, frequencies, steps):
    radius_squared, other_squared = k @ k, j @ j
    dot = k @ j
    radius_product = np.sqrt(float(radius_squared * other_squared))
    # Each screen uses its ordinary overlap and its curl overlap.
    ordinary = np.array([1, dot / radius_product])
    curl = np.array([dot, radius_product])
    right_in_left = np.linalg.solve(references[0], references[1])
    position_overlap = (
        references[0][:2].conj().T @ np.diag(speeds**2) @ references[1][:2]
    )
    phases = np.concatenate((frequencies, -frequencies), axis=1)
    free = np.array([np.diag(row) for row in phases])
    grid = np.linspace(START, END, 2 * steps + 1)
    generators = np.empty((len(grid), 2, 4, 4), dtype=complex)
    observables = np.empty_like(generators)
    for index, eta in enumerate(grid):
        rotation = np.exp(-1j * (eta - START) * phases)
        left_rotate = rotation.conj()[:, :, None]
        right_rotate = rotation[:, None, :]
        left, right = [
            doubled_hamiltonian(eta, frequency, reference)
            for frequency, reference in zip(frequencies, references)
        ]
        generators[index] = (
            -1j * left_rotate * (DOUBLED_SIGN @ np.array([left, right]) - free) * right_rotate
        )
        # The homogeneous left block supplies the mass, affine, and momentum
        # terms. Replace its curl factor with the exact mixed curl overlap.
        mixed = (
            ordinary[:, None, None] * (left @ right_in_left)
            + (curl - ordinary * radius_squared)[:, None, None] * position_overlap
        )
        observables[index] = weight(eta) * left_rotate[0] * mixed * right_rotate[1]
    return generators, observables


def pullback(frames, observable):
    return frames[0].conj().T @ observable @ frames[1]


def smeared_forms(k, j, speeds, references, frequencies, initial_frames, steps):
    """Integrate two interaction-picture flows and their mixed quadratic forms."""
    generators, observables = sampled_forms(k, j, speeds, references, frequencies, steps)
    frames = initial_frames.copy()
    integral = np.zeros((2, 4, 4), dtype=complex)
    step = (END - START) / steps
    for index in range(0, 2 * steps, 2):
        first = generators[index] @ frames
        second_frames = frames + step * first / 2
        second = generators[index + 1] @ second_frames
        third_frames = frames + step * second / 2
        third = generators[index + 1] @ third_frames
        fourth_frames = frames + step * third
        fourth = generators[index + 2] @ fourth_frames

        midpoint = observables[index + 1]
        integral += step / 6 * (
            pullback(frames, observables[index])
            + 2 * pullback(second_frames, midpoint)
            + 2 * pullback(third_frames, midpoint)
            + pullback(fourth_frames, observables[index + 2])
        )
        frames += step / 6 * (first + 2 * second + 2 * third + fourth)
    return integral


def check_direction(speeds, direction, multiples):
    derivative = leading_graph_derivative(START, speeds)
    direction_norm = np.linalg.norm(direction)
    predicted = pair_prediction(speeds, direction / direction_norm)
    predicted_norm = np.linalg.norm(predicted)
    assert predicted_norm > 0
    if speeds[0] == speeds[1]:
        assert np.max(np.abs(predicted.imag)) < 1e-14
    else:
        assert np.linalg.norm(predicted.imag) > 1e-4
    relative_errors = []
    corrected_norms = []
    print(f"speeds={tuple(map(float, speeds))} direction={tuple(map(int, direction))}")
    for multiple in multiples:
        k = multiple * direction
        j = k - TRANSFER
        radius, other_radius = np.linalg.norm(k), np.linalg.norm(j)
        frequencies = np.array([radius * speeds, other_radius * speeds])
        references = np.array([oscillator_frame(row) for row in frequencies])
        frames = np.array([
            ground_frame(doubled_hamiltonian(START, row, reference))[0]
            for row, reference in zip(frequencies, references)
        ])
        left_correction = initial_correction(radius, speeds, derivative)
        right_correction = initial_correction(other_radius, speeds, derivative)
        steps = ceil((END - START) * np.max(frequencies) / 0.025)
        coarse = smeared_forms(k, j, speeds, references, frequencies, frames, steps)
        fine = smeared_forms(k, j, speeds, references, frequencies, frames, 2 * steps)
        corrected = left_correction.conj().T @ fine @ right_correction
        corrected_coarse = left_correction.conj().T @ coarse @ right_correction

        error = max(np.linalg.norm(radius * pair - predicted) for pair in fine[:, :2, 2:])
        relative_errors.append(error / predicted_norm)
        scaled_norm = radius**2 * max(np.linalg.norm(pair) for pair in corrected[:, :2, 2:])
        corrected_norms.append(scaled_norm)
        refinement_error = radius**2 * max(
            np.linalg.norm(pair)
            for difference in (fine - coarse, corrected - corrected_coarse)
            for pair in difference[:, :2, 2:]
        )
        assert refinement_error < 0.001
        print(
            f"r={radius:3.0f} uncorrected rel.err={relative_errors[-1]:.6g} "
            f"r^2 corrected={scaled_norm:.8g} r^2 refinement={refinement_error:.3g}"
        )

    assert all(later < earlier for earlier, later in zip(relative_errors, relative_errors[1:]))
    assert relative_errors[-1] < 0.03
    assert max(corrected_norms) < 2
    assert corrected_norms[-1] / (multiples[-1] * direction_norm) < predicted_norm / 16


def main():
    for speeds in ((0.72, 0.72), (0.57, 0.81)):
        speed_array = np.array(speeds)
        check_direction(speed_array, np.array([1, 0, 0]), (24, 48, 96, 192, 384))
        check_direction(speed_array, np.array([3, 4, 0]), (6, 12, 24, 48, 96))


if __name__ == "__main__":
    main()
