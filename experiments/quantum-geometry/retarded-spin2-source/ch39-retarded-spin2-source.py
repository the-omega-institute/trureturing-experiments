"""Replay retarded source compatibility for the centered spin-two stencil."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product


SIGNS = (-1, 1, 1, 1)
SPATIAL_CELLS = tuple(product(range(4), repeat=3))
ENTRIES = tuple(combinations_with_replacement(range(4), 2))
MODE = (1, 0, -1, 0)


def shift(cell, axis, amount):
    point = list(cell)
    point[axis] += amount
    if axis:
        point[axis] %= 4
    return tuple(point)


def derivative(field, cell, axis, tau):
    step = tau if axis == 0 else 1
    return (field(shift(cell, axis, 1)) - field(shift(cell, axis, -1))) / (2 * Q(step))


def divergence(field, tau):
    @cache
    def current(cell, column):
        return sum(
            sign * derivative(lambda point: field(point, row, column), cell, row, tau)
            for row, sign in enumerate(SIGNS)
        )

    return current


def einstein(field, tau):
    current = divergence(field, tau)

    @cache
    def operator(cell, i, j):
        def entry(point):
            return field(point, i, j)

        wave = sum(
            sign * derivative(
                lambda point: derivative(entry, point, axis, tau), cell, axis, tau
            )
            for axis, sign in enumerate(SIGNS)
        )
        gauge = derivative(lambda point: current(point, j), cell, i, tau)
        gauge += derivative(lambda point: current(point, i), cell, j, tau)
        if i == j:
            gauge -= SIGNS[i] * sum(
                sign * derivative(lambda point: current(point, axis), cell, axis, tau)
                for axis, sign in enumerate(SIGNS)
            )
        return -wave + gauge

    return operator


def solve(source, tau, through):
    """Return the past-zero divergence-free solution up to the given slice."""

    slices = {}
    for n in range(2, through + 1):
        layer = {}
        for x in SPATIAL_CELLS:
            cell = (n - 2, *x)
            for i, j in ENTRIES:
                center = slices.get((cell, i, j), 0)
                laplacian = sum(
                    (slices.get((shift(cell, axis, 2), i, j), 0)
                     + slices.get((shift(cell, axis, -2), i, j), 0)
                     - 2 * center) / Q(4)
                    for axis in range(1, 4)
                )
                layer[((n, *x), i, j)] = (
                    2 * center + 4 * tau**2 * (laplacian + source(cell, i, j))
                    - slices.get(((n - 4, *x), i, j), 0)
                )
        slices.update(layer)

    def field(cell, i, j):
        if cell[0] <= 1:
            return 0
        assert cell[0] <= through
        return slices[(cell, min(i, j), max(i, j))]

    return field


def screen_source(pulse, mode=MODE):
    def source(cell, i, j):
        n, x, _, _ = cell
        return pulse.get(n, 0) * mode[x] * (int(i == j == 2) - int(i == j == 3))

    return source


def screen_trace(field, samples):
    return [field((2 * m, 0, 0, 0), 2, 2) for m in range(samples)]


def parity_solution(pulse, tau, spatial_eigenvalue, samples):
    values = [Q(0)]
    previous = Q(0)
    factor = 2 * (1 - 2 * tau**2 * spatial_eigenvalue)
    for m in range(samples - 1):
        current = values[-1]
        values.append(factor * current - previous + 4 * tau**2 * pulse.get(m, 0))
        previous = current
    return values


def check_equations(source, tau, start, stop, require_time_entries=False):
    solution = solve(source, tau, stop + 2)
    correction = einstein(solution, tau)
    stress_divergence = divergence(source, tau)
    solution_divergence = divergence(solution, tau)
    nonzero_time_entry = False
    for n in range(start, stop + 1):
        for x in SPATIAL_CELLS:
            cell = (n, *x)
            for column in range(4):
                assert stress_divergence(cell, column) == 0
                assert solution_divergence(cell, column) == 0
                nonzero_time_entry |= source(cell, 0, column) != 0
            for i, j in ENTRIES:
                assert correction(cell, i, j) == source(cell, i, j)
    if require_time_entries:
        assert nonzero_time_entry
    return solution


def check():
    pulse = {0: 1}
    source = screen_source(pulse)
    stable = check_equations(source, Q(1, 2), -2, 14)
    assert screen_trace(stable, 9) == [0, 1, 1, 0, -1, -1, 0, 1, 1]
    assert all(stable((2 * m + 1, 0, 0, 0), 2, 2) == 0 for m in range(8))
    resonant = check_equations(source, Q(1), -2, 10)
    assert screen_trace(resonant, 7) == [0, 4, -8, 12, -16, 20, -24]
    assert parity_solution(pulse, Q(1), 0, 6) == [0, 4, 8, 12, 16, 20]

    # Pulses with one versus two zeros in their transform at the repeated root.
    assert parity_solution({0: 1, 1: 1}, Q(1), 1, 6) == [0, 4, -4, 4, -4, 4]
    assert parity_solution({0: 1, 1: 2, 2: 1}, Q(1), 1, 6) == [0, 4, 0, 0, 0, 0]
    assert parity_solution({0: 1, 1: -1, 2: 1}, Q(1, 2), 1, 6) == [0, 1, 0, 0, 0, 0]

    # The product of the lambda=0 and lambda=1 quadratics closes both modes.
    two_mode_pulse = {0: 1, 2: -3, 4: 4, 6: -3, 8: 1}
    two_mode = screen_source(two_mode_pulse, mode=tuple(1 + value for value in MODE))
    closed = check_equations(two_mode, Q(1, 2), -2, 12)
    assert screen_trace(closed, 8) == [0, 2, -3, 2, 0, 0, 0, 0]

    # At tau=5/4 and lambda=1 the roots are -4 and -1/4.
    assert parity_solution(pulse, Q(5, 4), 1, 4) == [0, Q(25, 4), Q(-425, 16), Q(6825, 64)]
    assert parity_solution({0: 1, 1: 4}, Q(5, 4), 1, 5) == [
        0, Q(25, 4), Q(-25, 16), Q(25, 64), Q(-25, 256)
    ]

    # Applying the full operator to a symmetric compact field gives a conserved
    # stress with time entries and support starting at n=0.
    def trial(cell, i, j):
        n, x, y, _ = cell
        return Q(n == 2) * MODE[x] * MODE[y] * (int(i == j == 0) + int(i == j == 1))

    tau = Q(1, 2)
    check_equations(einstein(trial, tau), tau, -2, 8, require_time_entries=True)
    print("Retarded evolution reproduces both exact conserved sources in the full stencil.")
    print("The same screen pulse yields bounded or linearly growing responses as the step varies.")
    print("Parity transforms distinguish compact, bounded, resonant, and decaying tails.")


if __name__ == "__main__":
    check()
