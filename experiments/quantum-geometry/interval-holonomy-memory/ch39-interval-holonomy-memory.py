"""Exact rational checks of interval-reading bounds for plane-wave exit velocity."""

from fractions import Fraction as Q

CAP = Q(1, 4)
LIPSCHITZ = Q(1)
SAFETY = 1 - CAP / 2
GAP_START, GAP_END = Q(1, 2), Q(3, 4)
BASELINE_START, BASELINE_END = Q(1, 8), Q(3, 8)
SMOOTHING_RADIUS = Q(1, 1000)
SHAPE_MASS = Q(1, 280)


def shape(t):
    return t**3 * (1 - t)**3 / 2 if 0 <= t <= 1 else Q(0)


def check_uniform_cell_bound():
    slope = Q(1, 8)

    def total_primitive_mass(cells):
        width = Q(1, cells)
        mass = Q(0)
        for i in range(cells):
            left, right = i * width, (i + 1) * width
            midpoint = (left + right) / 2
            mean = slope * midpoint
            # This is the antiderivative of slope*t minus the measured cell mean.
            primitive_at_midpoint = slope * (midpoint**2 - left**2) / 2 - mean * (midpoint - left)
            assert slope * (right**2 - left**2) / 2 - mean * width == 0
            # Simpson's formula is exact for the cell's quadratic primitive.
            mass += abs(primitive_at_midpoint) * 4 * width / 6
        return mass

    for cells in (1, 2, 4, 8):
        assert total_primitive_mass(cells) == slope / (12 * cells**2)
        assert total_primitive_mass(cells) == 4 * total_primitive_mass(2 * cells)
    print("Uniform affine cell means attain the exact 1/(12 n²) primitive-mass factor.")


def adaptive_transcript(read):
    first = (Q(0), Q(4, 5))
    first_read = read(*first)
    second = (Q(1, 2), Q(5, 8) if first_read > 0 else Q(2, 3))
    second_read = read(*second)
    third = (Q(7, 12), Q(7, 10) if second_read == 0 else Q(7, 8))
    return ((first, first_read), (second, second_read), (third, read(*third)))


def check_adaptive_collision():
    baseline_width = BASELINE_END - BASELINE_START
    baseline_mass = baseline_width**2 * SHAPE_MASS
    assert baseline_mass == Q(1, 4480)

    def baseline_read(left, right):
        # Each fixture query contains the entire smoothed baseline or misses it.
        if left < BASELINE_START - SMOOTHING_RADIUS and right > BASELINE_END + SMOOTHING_RADIUS:
            return baseline_mass
        assert right < BASELINE_START - SMOOTHING_RADIUS or left > BASELINE_END + SMOOTHING_RADIUS
        return Q(0)

    baseline_transcript = adaptive_transcript(baseline_read)
    endpoints = {GAP_START, GAP_END}
    for interval, _ in baseline_transcript:
        endpoints.update(u for u in interval if GAP_START < u < GAP_END)
    endpoints = sorted(endpoints)
    gaps = tuple(zip(endpoints, endpoints[1:]))
    supports = [
        (left + 2 * SMOOTHING_RADIUS, right - 2 * SMOOTHING_RADIUS)
        for left, right in gaps
    ]
    assert all(left < right for left, right in supports)
    assert supports[0][0] - SMOOTHING_RADIUS > GAP_START

    alpha = Q(1, 20000)
    assert baseline_width / 128 < CAP and Q(3, 32) < LIPSCHITZ
    assert alpha <= min(CAP, LIPSCHITZ, SAFETY * baseline_mass / 2)

    def smoothed_primitive_at_query(u):
        for left, right in supports:
            assert not left - SMOOTHING_RADIUS <= u <= right + SMOOTHING_RADIUS
        return Q(0)

    def perturbed_read(left, right):
        perturbation = smoothed_primitive_at_query(right) - smoothed_primitive_at_query(left)
        return baseline_read(left, right) + perturbation

    assert baseline_transcript == adaptive_transcript(perturbed_read)
    assert [reading for _, reading in baseline_transcript] == [Q(1, 4480), Q(0), Q(0)]
    assert shape(Q(1, 2)) == Q(1, 128)
    primitive_mass = alpha * SHAPE_MASS * sum((right - left)**3 for left, right in supports)
    minimax_error = baseline_mass * primitive_mass / 4
    assert primitive_mass > 0
    assert minimax_error > Q(1, 10**15)
    print("Both smooth fixtures produce the same three adaptive interval readings.")
    print(f"The velocity separation is at least {2 * minimax_error}.")
    print(f"The worst-case error is at least {minimax_error}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_uniform_cell_bound()
    check_adaptive_collision()
