"""Exact disconnected-patch samples for the diameter threshold."""

from fractions import Fraction as Q


def patch_times(vertex, pairing_time, imbalance):
    """Opposite radii from x=0 must stay inside distinct axial balls."""
    midpoint_time = (vertex + pairing_time) / 2
    left_time, right_time = midpoint_time + imbalance, midpoint_time - imbalance
    for time in (left_time, right_time):
        assert Q(3) < time < vertex
        assert Q(3, 2) < vertex - time < Q(5, 2)
    assert left_time + right_time - vertex == pairing_time
    return left_time, right_time


def mixed_equation(vertex, pairing_time, imbalance, quiet_vertex):
    left_time, right_time = patch_times(vertex, pairing_time, imbalance)
    gap = vertex - pairing_time
    correction = quiet_vertex**2 - vertex**2
    h = vertex + pairing_time + correction / gap
    derivative = 1 + correction / gap**2
    second_derivative = 2 * correction / gap**3
    return (
        left_time * right_time * second_derivative
        - (pairing_time + vertex) * derivative
        + h
    )


def check_diameter():
    onset, ball_radius, center_distance = Q(3), Q(1, 2), Q(4)
    diameter = center_distance + 2 * ball_radius
    threshold = onset - diameter / 2
    individual_threshold = onset - ball_radius
    assert threshold == Q(1, 2)
    assert threshold < Q(1) < Q(2) < individual_threshold
    for speed in (Q(1), Q(4), Q(60)):
        for elapsed in (Q(0), diameter / (2 * speed), diameter / speed, 2 * diameter):
            allowance = min(diameter, speed * elapsed) - elapsed
            assert allowance <= diameter * (1 - 1 / speed)
    return threshold, individual_threshold


def main():
    threshold, individual_threshold = check_diameter()
    pairing_time = Q(1)
    first_vertex, second_vertex = Q(11, 2), Q(45, 8)
    equal_times, split_times = Q(0), Q(1, 8)
    assert mixed_equation(first_vertex, pairing_time, equal_times, first_vertex) == 0
    assert mixed_equation(first_vertex, pairing_time, split_times, first_vertex) == 0
    equal_readout = mixed_equation(second_vertex, pairing_time, equal_times, first_vertex)
    split_readout = mixed_equation(second_vertex, pairing_time, split_times, first_vertex)
    assert equal_readout == Q(-144625, 810448)
    assert split_readout == Q(-144269, 810448)
    print(f"Combined and individual pairing thresholds: {threshold}, {individual_threshold}")
    print(f"Second-vertex mixed equations: {equal_readout}, {split_readout}")


if __name__ == "__main__":
    main()
