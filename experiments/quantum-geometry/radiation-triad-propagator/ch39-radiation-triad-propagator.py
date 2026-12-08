"""Cutoff propagation of one marked radiation triad through quartic order.

Run with Python 3, NumPy, SciPy and mpmath. The optional positional arguments
select the pinned #2199 and #2242 tensor replays. Laurent interpolation uses
the full finite-dilation coefficients and checks held-out time points.
"""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre


GEOMETRY_SHA = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
QUARTIC_SHA = "28b2a46b59a66032104f77f003e76e41a3df794b50170f2dc154f59099f6d6fa"
DILATION = 64
START, MIDPOINT, END = .75, .96, 1.25
CUBIC_POWERS = tuple(range(-1, 6))
QUARTIC_POWERS = tuple(range(-4, 11))


def cubic(geometry, triad, time):
    c = 1 / mp.sqrt(3)
    length = 1 / (3 * c)
    volume = (2 * mp.pi)**3
    prefactor = length**3 / (4 * c**(mp.mpf(7) / 2) * mp.sqrt(2 * volume))
    normalization = mp.sqrt(mp.fprod(geometry["mode_norm"](vector) for vector in triad))
    bracket, _ = geometry["tensor_bracket"](triad, 1 / time, (1, 1, 1))
    return 2 * prefactor * time**2 * bracket / normalization


def quartic_sums(geometry, quartic, base, time_numerator):
    time = mp.mpf(time_numerator) / DILATION
    vectors = time_numerator * base
    self_terms = [quartic(geometry, vector, vector)[0] / 4 for vector in vectors]
    cross_terms = [quartic(geometry, left, right)[0] for left, right in combinations(vectors, 2)]
    assert max(abs(value.imag) for value in (*self_terms, *cross_terms)) < mp.mpf("1e-70")
    self_sum = mp.fsum(value.real for value in self_terms) / time**2
    cross_sum = mp.fsum(value.real for value in cross_terms) / time**2
    return self_sum, self_sum + cross_sum


def fit_laurent(nodes, powers, values, scale):
    matrix = mp.matrix([[time**power for power in powers] for time in nodes])
    return mp.lu_solve(matrix, [value / scale for value in values])


def evaluate(terms, powers, time):
    return sum(coefficient * time**power for coefficient, power in zip(terms, powers))


def integrate(terms, powers, time):
    return sum(
        coefficient * (
            np.log(time / START) if power == -1 else
            (time**(power+1) - START**(power+1)) / (power+1)
        )
        for coefficient, power in zip(terms, powers)
    )


def radiation_profiles(geometry, quartic):
    base = np.array(((1, 1, 0), (-1, 0, 1), (0, -1, -1)))
    triad = DILATION * base
    free = mp.fsum(geometry["mode_norm"](vector) for vector in triad) / mp.sqrt(3)

    cubic_nodes = [mp.mpf(index) / 64 for index in (48, 53, 58, 64, 69, 75, 80)]
    B_scale = abs(cubic(geometry, triad, mp.mpf(1)))
    B = fit_laurent(cubic_nodes, CUBIC_POWERS, [cubic(geometry, triad, time) for time in cubic_nodes], B_scale)
    indices = (48, 50, 52, 55, 57, 60, 62, 64, 66, 69, 72, 74, 76, 78, 80)
    quarter_nodes = [mp.mpf(index) / DILATION for index in indices]
    self_sums, alpha_sums = zip(*(quartic_sums(geometry, quartic, base, index) for index in indices))
    alpha_scale = alpha_sums[indices.index(DILATION)]
    self_fit = fit_laurent(quarter_nodes, QUARTIC_POWERS, self_sums, alpha_scale)
    alpha_fit = fit_laurent(quarter_nodes, QUARTIC_POWERS, alpha_sums, alpha_scale)

    max_error = mp.mpf(0)
    for index in (49, 67, 79):
        time = mp.mpf(index) / DILATION
        direct_B = cubic(geometry, triad, time)
        scaled_B = cubic(geometry, index * base, mp.mpf(1)) / time**mp.mpf("1.5")
        assert mp.almosteq(direct_B, scaled_B, rel_eps=mp.mpf("1e-60"))
        direct_self, direct_alpha = quartic_sums(geometry, quartic, base, index)
        errors = (
            abs(evaluate(B, CUBIC_POWERS, time)*B_scale / direct_B - 1),
            abs(evaluate(self_fit, QUARTIC_POWERS, time)*alpha_scale / direct_self - 1),
            abs(evaluate(alpha_fit, QUARTIC_POWERS, time)*alpha_scale / direct_alpha - 1),
        )
        max_error = max(max_error, *errors)
    assert max_error < mp.mpf("1e-45")
    print(f"Full tensor Laurent fit agrees at three held-out times, max relative error {mp.nstr(max_error, 5)}.")
    print(f"Unit-slice alpha*nu/|B|^2={mp.nstr(alpha_scale*free/B_scale**2, 11)}.")
    return (
        float(free), float(alpha_scale * free / B_scale**2),
        np.array(list(B), dtype=complex),
        np.array(list(alpha_fit), dtype=float), np.array(list(self_fit), dtype=float),
    )


def propagate(profiles, x, initial, start, end, tolerance):
    free, ratio, cubic_fit, alpha_fit, self_fit = profiles
    numbers = np.arange(len(initial), dtype=float)
    weights = (numbers[:-1] + 1)**1.5

    def phase_integral(time):
        return free * (
            (time - START) * numbers + ratio*x**2 * (
                numbers**2 * integrate(alpha_fit, QUARTIC_POWERS, time)
                - numbers * integrate(self_fit, QUARTIC_POWERS, time)
            )
        )

    def rhs(time, state):
        diagonal_phase = phase_integral(time)
        link = free*x * evaluate(cubic_fit, CUBIC_POWERS, time) * weights
        link *= np.exp(1j * np.diff(diagonal_phase))
        moved = np.zeros_like(state)
        moved[1:] -= 1j * link * state[:-1]
        moved[:-1] -= 1j * link.conjugate() * state[1:]
        return moved

    rotated = np.exp(1j * phase_integral(start)) * initial
    result = solve_ivp(rhs, (start, end), rotated, method="DOP853", rtol=tolerance, atol=tolerance / 80)
    assert result.success
    output = np.exp(-1j * phase_integral(end)) * result.y[:, -1]
    assert abs(np.linalg.norm(output) - np.linalg.norm(initial)) < 2e-9
    return output, result.nfev


def fixed_state(cutoff):
    initial = np.zeros(cutoff + 1, dtype=complex)
    initial[[0, 4, 9]] = (2, 1j, -1)
    return initial / np.linalg.norm(initial)


def check_flow(profiles):
    free, ratio, cubic_fit, alpha_fit, _ = profiles
    x, tight = .12, 3e-12
    for time in np.linspace(START, END, 41):
        alpha = evaluate(alpha_fit, QUARTIC_POWERS, time)
        B = evaluate(cubic_fit, CUBIC_POWERS, time)
        assert alpha > 0 and ratio*alpha / abs(B)**2 >= 7.9

    cutoffs = (12, 20, 32, 48)
    reference, evaluations = propagate(profiles, x, fixed_state(cutoffs[-1]), START, END, tight)
    differences = []
    for cutoff in cutoffs[:-1]:
        result, _ = propagate(profiles, x, fixed_state(cutoff), START, END, tight)
        difference = np.linalg.norm(reference - np.pad(result, (0, cutoffs[-1] - cutoff)))
        differences.append(difference)
        print(f"Cutoff {cutoff} to {cutoffs[-1]} on fixed input, norm difference {difference:.7g}.")
    assert differences[0] > 1e-4
    assert differences[2] < differences[1] < differences[0]
    assert differences[-1] < 3e-6

    occupation = cutoffs[-1]
    initial = fixed_state(occupation)
    mid, _ = propagate(profiles, x, initial, START, MIDPOINT, tight)
    composed, _ = propagate(profiles, x, mid, MIDPOINT, END, tight)
    backward, _ = propagate(profiles, x, reference, END, START, tight)
    coarse, _ = propagate(profiles, x, initial, START, END, 3e-10)
    errors = [np.linalg.norm(composed - reference), np.linalg.norm(backward - initial),
              np.linalg.norm(coarse - reference)]
    assert max(errors) < 3e-8
    print(f"Composition, reversal and tolerance errors {np.array(errors)}.")
    print(f"Tight reference at cutoff {occupation} took {evaluations} tridiagonal evaluations.")

    free_phase = np.exp(-1j * free * (END - START) * np.arange(occupation + 1))
    free_output = free_phase * initial
    nodes, weights = roots_legendre(192)
    times = (START + END) / 2 + (END - START) / 2 * nodes
    first_link = free * (END - START) / 2 * np.dot(
        weights, evaluate(cubic_fit, CUBIC_POWERS, times) * np.exp(1j * free * (times - START))
    )
    occupation_weights = np.arange(1, occupation + 1)**1.5
    derivative = np.zeros_like(initial)
    derivative[1:] -= 1j * first_link * occupation_weights * initial[:-1]
    derivative[:-1] -= 1j * first_link.conjugate() * occupation_weights * initial[1:]
    derivative *= free_phase
    assert np.linalg.norm(derivative) > 0
    errors = []
    for coupling in (.002, .001, .0005, .00025, .000125):
        result, _ = propagate(profiles, coupling, initial, START, END, tight)
        errors.append(np.linalg.norm(result - free_output))
    assert errors[-1] < .03
    assert all(next_error < previous for previous, next_error in zip(errors, errors[1:]))
    print(f"Fixed-input convergence to free evolution {np.array(errors)}.")
    coupling = .000125
    positive, _ = propagate(profiles, coupling, initial, START, END, tight)
    negative, _ = propagate(profiles, -coupling, initial, START, END, tight)
    derivative_error = np.linalg.norm((positive-negative) / (2*coupling) - derivative) / np.linalg.norm(derivative)
    assert derivative_error < .005
    print(f"Independent first-order Duhamel derivative relative error {derivative_error:.8g}.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "geometry", nargs="?", type=Path,
        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py",
    )
    parser.add_argument(
        "quartic", nargs="?", type=Path,
        default=adjacent / "marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py",
    )
    paths = parser.parse_args()
    assert sha256(paths.geometry.read_bytes()).hexdigest() == GEOMETRY_SHA
    assert sha256(paths.quartic.read_bytes()).hexdigest() == QUARTIC_SHA
    geometry = run_path(str(paths.geometry))
    quartic = run_path(str(paths.quartic))
    mp.mp.dps = 130
    check_flow(radiation_profiles(geometry, quartic["quartic_tensor"]))


if __name__ == "__main__":
    main()
