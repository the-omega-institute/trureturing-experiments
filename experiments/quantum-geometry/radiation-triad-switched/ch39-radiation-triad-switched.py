"""Switched occupation-cutoff replay for the marked radiation triad.

Run with Python 3, NumPy, SciPy and mpmath. Optional positional paths
select the pinned propagator, tensor geometry and quartic replays.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from time import perf_counter

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline


PROPAGATOR_SHA = "2994eb23406cc6f398d1878fbe875263d0a8bee19c93901a606855e5a528c235"
GEOMETRY_SHA = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
QUARTIC_SHA = "28b2a46b59a66032104f77f003e76e41a3df794b50170f2dc154f59099f6d6fa"
START, MIDDLE, END = .75, 1., 1.25
COUPLING, LYAPUNOV_POWER, ENERGY_SHIFT = .18, .5, 4.
TOLERANCE = 4e-12


def envelope(time):
    y = (time - MIDDLE) / (END - MIDDLE)
    inside = np.abs(y) < 1
    exponent = np.divide(-1., 1 - y*y, out=np.full_like(y, -np.inf, dtype=float), where=inside)
    return np.exp(1 + exponent)


def profile_functions(propagator, profiles):
    free, ratio, cubic_fit, alpha_fit, self_fit = profiles
    evaluate = propagator["evaluate"]
    cubic_powers = propagator["CUBIC_POWERS"]
    quartic_powers = propagator["QUARTIC_POWERS"]

    def cubic(time):
        return evaluate(cubic_fit, cubic_powers, time)

    def quartic(time):
        return (
            ratio * evaluate(alpha_fit, quartic_powers, time),
            ratio * evaluate(self_fit, quartic_powers, time),
        )

    return free, cubic, quartic


def check_rows(cubic, quartic):
    grid = np.linspace(START, END, 501)
    switching = envelope(grid)
    assert (switching[[0, -1]] == 0).all() and switching[250] == 1
    assert np.all(np.diff(switching[:251]) > 0) and np.all(np.diff(switching[250:]) < 0)

    # In free-energy units H has diagonals n+x^2(alpha*n^2-self*n)
    # and links x*B*(n+1)^(3/2), where x is the effective coupling.
    # Minimize the exact row in x analytically at each sampled time.
    numbers = np.arange(1, 8193, dtype=float)
    p = LYAPUNOV_POWER
    links = (numbers + 1)**1.5 + numbers**1.5
    minimum = float("inf")
    minimum_tail_ratio = float("inf")
    for time in grid:
        upper, correction = quartic(time)
        q = (p + 2) * (upper * numbers**2 - correction * numbers)
        assert np.min(q) > 0
        b = (p + 1) * abs(cubic(time)) * links
        worst_x = np.minimum(COUPLING, b / (2 * q))
        row = p * (numbers + ENERGY_SHIFT) + q * worst_x**2 - b * worst_x
        zero_row = p * ENERGY_SHIFT - (p + 1) * COUPLING * abs(cubic(time))
        minimum = min(minimum, zero_row, float(np.min(row)))
        minimum_tail_ratio = min(minimum_tail_ratio, float(np.min(row[31:] / numbers[31:])))
    assert minimum > 0 and minimum_tail_ratio > .2
    print(f"p=1/2 directed row minimum {minimum:.8f}, row/n for n≥32 bounded below by {minimum_tail_ratio:.8f} "
          "on the sampled times and entire effective-coupling interval.")


def make_solver(free, cubic, quartic):
    # Integrate the diagonal once and evolve only the tridiagonal links.
    grid = np.linspace(START, END, 4097)
    alpha, self_term = quartic(grid)
    integrals = CubicSpline(grid, np.array([alpha, self_term]).T * envelope(grid)[:, None]**2)
    integral = integrals.antiderivative()
    origin = integral(START)
    for time in (.837, .994, 1.191, END):
        expected = [
            quad(lambda t: envelope(t)**2 * quartic(t)[index], START, time, epsabs=1e-13)[0]
            for index in range(2)
        ]
        np.testing.assert_allclose(integral(time) - origin, expected, atol=4e-13, rtol=0)

    def solve(initial, start, end, tolerance=TOLERANCE, *, direct=False):
        numbers = np.arange(len(initial), dtype=float)
        links = (numbers[:-1] + 1)**1.5

        def phase_integral(time):
            coefficients = integral(time) - origin
            return free * (
                (time - START) * numbers
                + COUPLING**2 * numbers * (coefficients[0] * numbers - coefficients[1])
            )

        def rhs(time, state):
            x = float(COUPLING * envelope(time))
            link = free * x * cubic(time) * links
            if direct:
                alpha_now, self_now = quartic(time)
                diagonal = free * numbers * (1 + x*x * (alpha_now*numbers - self_now))
                output = -1j * diagonal * state
            else:
                link *= np.exp(1j * np.diff(phase_integral(time)))
                output = np.zeros_like(state)
            output[1:] -= 1j * link * state[:-1]
            output[:-1] -= 1j * link.conjugate() * state[1:]
            return output

        initial = initial if direct else np.exp(1j * phase_integral(start)) * initial
        result = solve_ivp(
            rhs, (start, end), initial, method="DOP853", rtol=tolerance, atol=tolerance / 80,
            max_step=.02, dense_output=True,
        )
        assert result.success

        def at(time):
            output = result.sol(time)
            return output if direct else np.exp(-1j * phase_integral(time)) * output

        assert abs(np.linalg.norm(at(end)) - np.linalg.norm(initial)) < 3e-9
        return at, result.nfev

    return solve


def fixed_state(cutoff):
    state = np.zeros(cutoff + 1, dtype=complex)
    state[[0, 4, 9]] = (2, 1j, -1)
    return state / np.linalg.norm(state)


def check_flows(free, solve):
    cutoffs = (12, 20, 32, 44)
    high = cutoffs[-1]
    forward, backward = {}, {}
    for cutoff in cutoffs:
        initial = fixed_state(cutoff)
        forward[cutoff], steps_forward = solve(initial, START, END)
        backward[cutoff], steps_backward = solve(initial, END, START)
        print(f"Cutoff {cutoff}, forward and backward tridiagonal evaluations {steps_forward}, {steps_backward}.")

    for results, endpoint in ((forward, END), (backward, START)):
        reference = results[high](endpoint)
        errors = [
            np.linalg.norm(reference - np.pad(results[cutoff](endpoint), (0, high - cutoff)))
            for cutoff in cutoffs[:-1]
        ]
        assert errors[0] > 1e-4 and errors[-1] < 3e-6
        assert errors[2] < errors[1] < errors[0]
        tails = [np.linalg.norm(reference[occupation:]) for occupation in (12, 20, 32)]
        assert tails[2] < tails[1] < tails[0]
        print(f"Endpoint {endpoint}, nested cutoff norm errors {errors}, reference tail norms {tails}.")

    initial = fixed_state(high)
    for path, first, last in ((forward[high], START, END), (backward[high], END, START)):
        returned, _ = solve(path(last), last, first)
        half, _ = solve(path(MIDDLE), MIDDLE, last)
        errors = [np.linalg.norm(returned(first) - initial), np.linalg.norm(half(last) - path(last))]
        assert max(errors) < 3e-8
        reverse_direction = 1 if first < last else -1
        trims = (.045, .025, .0125)
        endpoint_errors = []
        numbers = np.arange(high + 1)
        reference = path(last)
        for trim in trims:
            terminal = last - reverse_direction * trim
            free_tail = np.exp(-1j * free * (last-terminal) * numbers) * path(terminal)
            endpoint_errors.append(np.linalg.norm(reference - free_tail))
        assert endpoint_errors[-1] < .02 * endpoint_errors[0]
        print(f"Endpoint {last}, reversal and composition errors {errors}. "
              f"Free-tail approximation errors {endpoint_errors}.")

    direct, _ = solve(fixed_state(12), START, END, direct=True)
    solver_error = np.linalg.norm(direct(END) - forward[12](END))
    assert solver_error < 2e-8
    print(f"Independent direct versus diagonal interaction-picture solver error {solver_error:.8g}.")


def load_pinned(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest
    return run_path(str(path))


def main():
    start = perf_counter()
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "propagator", nargs="?", type=Path,
        default=adjacent / "radiation-triad-propagator/ch39-radiation-triad-propagator.py",
    )
    parser.add_argument(
        "geometry", nargs="?", type=Path,
        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py",
    )
    parser.add_argument(
        "quartic", nargs="?", type=Path,
        default=adjacent / "marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py",
    )
    paths = parser.parse_args()
    propagator = load_pinned(paths.propagator, PROPAGATOR_SHA)
    geometry = load_pinned(paths.geometry, GEOMETRY_SHA)
    quartic = load_pinned(paths.quartic, QUARTIC_SHA)
    mp.mp.dps = 130
    profiles = propagator["radiation_profiles"](geometry, quartic["quartic_tensor"])
    free, cubic, quartic = profile_functions(propagator, profiles)
    check_rows(cubic, quartic)
    check_flows(free, make_solver(free, cubic, quartic))
    print(f"Replay runtime {perf_counter() - start:.2f} seconds.")


if __name__ == "__main__":
    main()
