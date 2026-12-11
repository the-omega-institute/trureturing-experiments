"""Replay the moving trial threshold, pairing gap and causal margin."""

from fractions import Fraction as Q


def unit_primitive(x):
    x = min(Q(1), max(Q(0), x))
    return 10 * x**3 - 15 * x**4 + 6 * x**5


def upper_integral(q, center, half_width):
    """Tail of a unit-mass sample lobe on the specified interval."""
    x = (q - center + half_width) / (2 * half_width)
    return 1 - unit_primitive(x)


def hidden_tail(q):
    """Tail of equal lobes of opposite signs in one gap."""
    lobe_width = Q(1, 16)
    return upper_integral(q, Q(-17, 8), lobe_width) - upper_integral(q, Q(-15, 8), lobe_width)


def bridge_tail(q):
    """Tail of equal lobes on opposite sides of the visible island."""
    lobe_width = Q(1, 16)
    return upper_integral(q, Q(-2), lobe_width) - upper_integral(q, Q(-6), lobe_width)


def check_radial_guard():
    """An exact radial path for a speed bound linear in distance to the sphere."""
    onset, source_time, edge = Q(3), Q(4), Q(-2)
    initial_gap = source_time - edge
    for elapsed in (Q(0), Q(1, 2), Q(2), Q(10**6)):
        gap = initial_gap / (1 + elapsed)
        radial_distance = elapsed + 2 * (initial_gap - gap)
        radial_speed = 1 + 2 * initial_gap / (1 + elapsed)**2
        time = source_time + elapsed
        sphere_radius = time + source_time - 2 * edge
        assert sphere_radius - radial_distance == 2 * gap
        assert radial_speed <= 1 + 2 * gap
        assert (time + source_time - radial_distance) / 2 - edge == gap > 0
        assert source_time > onset
    return initial_gap / 3


def main():
    center_time, center_separation, half_width = Q(4), Q(16), Q(1, 8)
    first = center_time - center_separation / 2 - 2 * half_width
    last = center_time - center_separation / 2 + 2 * half_width
    assert (first, last) == (Q(-17, 4), Q(-15, 4))
    assert center_time - 2 * half_width > Q(2)

    for sample in (first, (first + last) / 2, last):
        assert hidden_tail(sample) == 0
        assert bridge_tail(sample) == 1
    assert hidden_tail(Q(-2)) == -1

    hidden_readout = hidden_tail(Q(-4)) / center_separation
    bridge_readout = bridge_tail(Q(-4)) / center_separation
    distant_gap_readout = hidden_tail(Q(-2)) / Q(12)
    assert (hidden_readout, bridge_readout, distant_gap_readout) == (0, Q(1, 16), -Q(1, 12))
    print(f"Cross-box visible interval: ({first}, {last})")
    print(f"Two central-box responses: {hidden_readout}, {bridge_readout}")
    print(f"Separated response in the pairing gap: {distant_gap_readout}")
    print(f"Radial pairing margin after two time units: {check_radial_guard()}")


if __name__ == "__main__":
    main()
