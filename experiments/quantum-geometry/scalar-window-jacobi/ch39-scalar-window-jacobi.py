"""Exact controls for recovering transverse Jacobi transfers from scalar windows."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
INVERSE = run_path(str(LAB / "scalar-window-polarizations" / "ch39-scalar-window-polarizations.py"))
INTERVAL = run_path(str(LAB / "interval-holonomy-memory" / "ch39-interval-holonomy-memory.py"))
dot = INVERSE["dot"]
subtract = INVERSE["subtract"]
clock_read = INVERSE["scalar_readout"]
clock = INVERSE["previous"]["CLOCK"]
reconstruct = INVERSE["recover_coefficients"]
adaptive_transcript = INTERVAL["adaptive_transcript"]


def matrix_product(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
        for row in left
    )


def curvature(polarization):
    a, b = polarization
    return ((a, b), (b, -a))


def rotate(matrix, rotation):
    return matrix_product(rotation, matrix_product(matrix, tuple(zip(*rotation))))


def check_grid():
    grid = tuple(Q(i, 4) for i in range(5))
    profiles = (
        lambda u: (0, 0),
        lambda u: (u, 2 * u),
        lambda u: (u, u * u),
    )
    rotation = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))
    reflection = (rotation[0], tuple(-value for value in rotation[1]))
    for expected_rank, profile in enumerate(profiles):
        readings = {}

        def read(a, b):
            key = tuple(sorted((a, b)))
            if a == b:
                return Q(0)
            if key not in readings:
                integral = subtract(profile(b), profile(a))
                readings[key] = clock_read(integral, (Q(2, 3), Q(-1, 7)), clock)
            return readings[key]

        lengths = [read(0, t) for t in grid]
        first = next((t for t, length in zip(grid, lengths) if length > 0), None)
        if first is None:
            assert expected_rank == 0
            recovered = ((0, 0),) * len(grid)
        else:
            first_length = read(0, first)
            products = tuple((first_length + length - read(first, t)) / 2
                             for t, length in zip(grid, lengths))
            second = next((t for t, length, pair in zip(grid, lengths, products)
                           if first_length * length > pair**2), None)
            if second is None:
                assert expected_rank == 1
                recovered = tuple(tuple(pair * c / first_length for c in profile(first))
                                  for pair in products)
            else:
                assert expected_rank == 2
                anchors = (profile(first), profile(second))
                recovered = tuple(
                    tuple(dot(axis, reconstruct(read, t, (first, second)))
                          for axis in zip(*anchors))
                    for t in grid
                )
        assert recovered == tuple(map(profile, grid))
        assert len(readings) <= 3 * (len(grid) - 1)

    for a, b in ((Q(1, 7), Q(-4, 25)), (Q(0), Q(1))):
        reflected = rotate(curvature((a, b)), reflection)
        rotated_a = Q(-7, 25) * a - Q(24, 25) * b
        rotated_b = Q(24, 25) * a - Q(7, 25) * b
        assert reflected == curvature((rotated_a, -rotated_b))
    print("Exact grid reconstruction verifies ranks zero, one, and two and the common screen action.")


def check_trace_separation():
    gap_low, gap_high = INTERVAL["GAP_START"], INTERVAL["GAP_END"]
    baseline_left, baseline_right = INTERVAL["BASELINE_START"], INTERVAL["BASELINE_END"]
    radius = INTERVAL["SMOOTHING_RADIUS"]
    shape_mass = INTERVAL["SHAPE_MASS"]
    baseline_mass = (baseline_right - baseline_left)**2 * shape_mass
    cap = INTERVAL["CAP"]
    g = 1 - cap / 2

    def baseline_integral(left, right):
        if left < baseline_left - radius and right > baseline_right + radius:
            return baseline_mass
        assert left > baseline_right + radius or right < baseline_left - radius
        return Q(0)

    def baseline_read(left, right):
        return clock_read((baseline_integral(left, right), 0), (Q(2, 3), 0), clock)

    original = adaptive_transcript(baseline_read)
    points = sorted({gap_low, gap_high} | {
        u for interval, _ in original for u in interval if gap_low < u < gap_high
    })
    supports = tuple((left + 2*radius, right - 2*radius)
                     for left, right in zip(points, points[1:]))
    assert all(left < right for left, right in supports)

    def primitive_at_query(t):
        assert all(t < left - radius or t > right + radius for left, right in supports)
        return Q(0)

    def perturbed_read(left, right):
        value = baseline_integral(left, right) + primitive_at_query(right) - primitive_at_query(left)
        return clock_read((value, 0), (Q(2, 3), 0), clock)

    assert original == adaptive_transcript(perturbed_read)
    assert [value for _, value in original] == [Q(1, 4480)**2, Q(0), Q(0)]

    alpha = Q(1, 20000)
    assert alpha <= min(cap, INTERVAL["LIPSCHITZ"], g*g*baseline_mass / 2)
    primitive_mass = alpha * shape_mass * sum((right - left)**3 for left, right in supports)
    positive_drop = baseline_mass * primitive_mass / 2
    negative_drop = g * baseline_mass * primitive_mass / 2
    trace_drop = positive_drop + negative_drop
    assert trace_drop / 4 > Q(1, 10**15)

    # Check the individual transfer-block difference on the analytic proof
    # bounds. Its trace, unlike either entry, survives a common screen change.
    drops = ((positive_drop, 0), (0, negative_drop))
    rotation = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))
    rotated = rotate(drops, rotation)
    assert rotated[0][0] + rotated[1][1] == trace_drop
    print(f"The identical adaptive scalar transcript gives a transfer trace gap at least {trace_drop}.")
    print(f"The worst-case quotient error in this fixture is at least {trace_drop / 4}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_grid()
    check_trace_separation()
