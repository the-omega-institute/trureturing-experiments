"""Weak-coupling coefficient and remainder replay for the switched triad.

The first fixture uses the pinned radiation profiles and the original switch.
The second rotates the cubic coefficient at the free gap to give a larger
highest-occupation amplitude. Run with Python 3, NumPy, SciPy and mpmath.
"""

from argparse import ArgumentParser
from hashlib import sha256
from math import factorial, sqrt
from pathlib import Path
from runpy import run_path
from time import perf_counter

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre


SWITCH_SHA = "cf688d0edb29373a3436543eff92c08b3b5e1453c113a0ce4ff303f15575b308"
ORDER = 8
TOLERANCE = 5e-13
START, END = .75, 1.25


def load_pinned(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return run_path(str(path))


def interactions(switch, profiles, rotating=False):
    free, cubic, quartic = profiles

    def coefficients(time):
        envelope = switch["envelope"](time)
        phase = 1 if rotating else np.exp(1j * free * (time - START))
        cubic_link = free * envelope * cubic(time) * phase
        alpha, self_term = quartic(time)
        return cubic_link, free * envelope**2 * alpha, free * envelope**2 * self_term

    return coefficients


def solve_rhs(rhs, initial):
    result = solve_ivp(
        rhs, (START, END), initial, method="DOP853", rtol=TOLERANCE,
        atol=TOLERANCE / 100, max_step=.0125,
    )
    assert result.success
    return result.y[:, -1]


def integrate_coefficients(interaction, cutoff, initial):
    numbers = np.arange(cutoff + 1)
    occupation_links = (numbers[:-1] + 1)**1.5
    initial_coefficients = np.zeros((ORDER + 1, cutoff + 1), complex)
    initial_coefficients[0] = initial

    def rhs(time, flat):
        columns = flat.reshape(initial_coefficients.shape)
        moved = np.zeros_like(columns)
        cubic, alpha, self_term = interaction(time)
        links = cubic * occupation_links
        moved[1:, 1:] -= 1j * columns[:-1, :-1] * links
        moved[1:, :-1] -= 1j * columns[:-1, 1:] * links.conjugate()
        moved[2:] -= 1j * columns[:-2] * numbers * (alpha * numbers - self_term)
        return moved.ravel()

    return solve_rhs(rhs, initial_coefficients.ravel()).reshape(initial_coefficients.shape)


def direct_evolution(interaction, coupling, initial):
    numbers = np.arange(len(initial))
    occupation_links = (numbers[:-1] + 1)**1.5

    def rhs(time, state):
        cubic, alpha, self_term = interaction(time)
        links = coupling * cubic * occupation_links
        moved = -1j * coupling**2 * numbers * (alpha * numbers - self_term) * state
        moved[1:] -= 1j * links * state[:-1]
        moved[:-1] -= 1j * links.conjugate() * state[1:]
        return moved

    result = solve_rhs(rhs, initial)
    assert abs(np.linalg.norm(result) - np.linalg.norm(initial)) < 1e-11
    return result


def state_at(cutoff, seed):
    state = np.zeros(cutoff + 1, dtype=complex)
    if seed == "vacuum":
        state[0] = 1
    else:
        state[[0, 2, 3]] = np.array([2, 1j, -1]) / sqrt(6)
    return state


def verify_support_and_cutoffs(interaction, seed):
    last = 0 if seed == "vacuum" else 3
    smaller, larger = last + ORDER, last + ORDER + 6
    low = integrate_coefficients(interaction, smaller, state_at(smaller, seed))
    high = integrate_coefficients(interaction, larger, state_at(larger, seed))
    deviations = np.linalg.norm(high[:, :smaller + 1] - low, axis=1)
    relative = deviations / np.maximum(np.linalg.norm(low, axis=1), 1e-14)
    assert max(relative) < 1e-7
    for j, coefficient in enumerate(high):
        # Each power of the coupling can increase occupation by at most one.
        assert not np.any(coefficient[last + j + 1:])
    print(f"{seed} coefficients agree through order {ORDER} across cutoffs {smaller} and {larger}, "
          f"maximum relative difference {max(relative):.6g}.")
    return high


def scalar_transition(interaction):
    nodes, weights = roots_legendre(512)
    times = (START + END) / 2 + (END - START) / 2 * nodes
    return -1j * (END - START) / 2 * np.dot(weights, interaction(times)[0])


def check_top(vacuum_coefficients, transition, order, *, relative_tolerance):
    print(f"Separately integrated single-step coefficient has magnitude {abs(transition):.9g}.")
    assert abs(transition) > 1e-9
    ratios = []
    for j in range(1, order + 1):
        expected = transition**j * sqrt(factorial(j))
        ratios.append(vacuum_coefficients[j, j] / expected)
    np.testing.assert_allclose(ratios, np.ones(order), rtol=relative_tolerance, atol=0)
    print(f"Highest-occupation ratios through order {order}, maximum deviation "
          f"{np.max(np.abs(np.array(ratios) - 1)):.6g}.")


def check_remainders(interaction, columns):
    cutoff = columns.shape[1] - 1
    initial = state_at(cutoff, "superposition")
    # Small real couplings resolve the first omitted term above solver error.
    for order, initial_coupling in ((3, .003), (5, .007), (7, .012)):
        norms, ratios = [], []
        next_size = np.linalg.norm(columns[order + 1])
        assert next_size > 0
        for coupling in (initial_coupling, initial_coupling / 2, initial_coupling / 4):
            direct = direct_evolution(interaction, coupling, initial)
            approximation = np.polynomial.polynomial.polyval(coupling, columns[:order + 1])
            error = np.linalg.norm(direct - approximation)
            if coupling == initial_coupling:
                extended = direct_evolution(interaction, coupling, state_at(cutoff + 6, "superposition"))
                assert np.linalg.norm(extended - np.pad(direct, (0, 6))) < error * .005
            norms.append(error)
            ratios.append(error / (coupling**(order + 1) * next_size))
        assert norms[0] > norms[1] > norms[2] > 1e-11
        assert abs(ratios[-1] - 1) < .18
        print(f"Taylor order {order}, normalized finite-coupling remainder ratios {ratios}.")


def main():
    begin = perf_counter()
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    for argument, slug in (
        ("switch", "radiation-triad-switched"),
        ("propagator", "radiation-triad-propagator"),
        ("geometry", "marked-radiation-nonplanar-symbol"),
        ("quartic", "marked-radiation-quartic-wick"),
    ):
        parser.add_argument(argument, nargs="?", type=Path, default=adjacent / f"{slug}/ch39-{slug}.py")
    paths = parser.parse_args()
    switch = load_pinned(paths.switch, SWITCH_SHA)
    propagator = load_pinned(paths.propagator, switch["PROPAGATOR_SHA"])
    geometry = load_pinned(paths.geometry, switch["GEOMETRY_SHA"])
    quartic = load_pinned(paths.quartic, switch["QUARTIC_SHA"])
    mp.mp.dps = 130
    profiles = switch["profile_functions"](
        propagator, propagator["radiation_profiles"](geometry, quartic["quartic_tensor"])
    )

    print("Actual switched radiation fixture.")
    actual = interactions(switch, profiles)
    vacuum = verify_support_and_cutoffs(actual, "vacuum")
    check_top(vacuum, scalar_transition(actual), 5, relative_tolerance=2e-5)
    finite = verify_support_and_cutoffs(actual, "superposition")
    check_remainders(actual, finite)

    print("Rotating-phase fixture with the same envelope and quartic profile.")
    rotating = interactions(switch, profiles, rotating=True)
    vacuum = verify_support_and_cutoffs(rotating, "vacuum")
    check_top(vacuum, scalar_transition(rotating), ORDER, relative_tolerance=2e-8)
    print(f"Replay runtime {perf_counter() - begin:.2f} seconds.")


if __name__ == "__main__":
    main()
