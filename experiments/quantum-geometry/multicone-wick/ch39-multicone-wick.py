"""Exact cone, phase and finite harmonic-sum fixtures for the Wick construction."""

from fractions import Fraction


def spatial_norm_squared(covector, scale):
    _, x, y, z = covector
    return scale * (x**2 + y**2) + scale**-4 * z**2


def inverse_metric_norm(covector, scale, speed_squared):
    return -covector[0] ** 2 + speed_squared * spatial_norm_squared(covector, scale)


def in_future_cone(covector, scale, speed_squared):
    return covector[0] <= 0 and inverse_metric_norm(covector, scale, speed_squared) <= 0


def negate(covector):
    return tuple(-component for component in covector)


def admissible_kernel(covectors, scale, speed_squared):
    entirely_future = all(in_future_cone(p, scale, speed_squared) for p in covectors)
    entirely_past = all(in_future_cone(negate(p), scale, speed_squared) for p in covectors)
    return not (entirely_future or entirely_past)


def check_cones_and_phase():
    scale = Fraction(4)
    root_scale = Fraction(2)
    slow = Fraction(1, 2)
    graph_normal = (-slow * root_scale, 1, 0, 0)
    other_normal = negate(graph_normal)
    assert inverse_metric_norm(graph_normal, scale, slow**2) == 0
    assert inverse_metric_norm(graph_normal, scale, 1) == 3
    assert inverse_metric_norm(graph_normal, scale, Fraction(7, 25)) == Fraction(3, 25)
    assert admissible_kernel((graph_normal,), scale, 1)
    assert not admissible_kernel((graph_normal,), scale, slow**2)
    assert not admissible_kernel((other_normal,), scale, slow**2)
    assert admissible_kernel((graph_normal, other_normal), scale, slow**2)

    # W has slot covectors (graph_normal, other_normal).
    # A contraction cancels these against the other slots of the kernels.
    future = (-1, 0, 0, 0)
    past = negate(future)
    first_kernel = (future, other_normal)
    second_kernel = (graph_normal, past)
    assert admissible_kernel(first_kernel, scale, slow**2)
    assert admissible_kernel(second_kernel, scale, slow**2)
    assert admissible_kernel((future, past), scale, slow**2)
    assert not admissible_kernel((graph_normal, future), scale, slow**2)

    # s(t)=1+t and t=3. Integrate sqrt(s) exactly from zero.
    integral = Fraction(2, 3) * (root_scale**3 - 1)
    graph_position = slow * integral
    momentum = Fraction(3)
    acoustic_phase = slow * abs(momentum) * integral
    assert graph_position == Fraction(7, 3)
    assert momentum * graph_position - acoustic_phase == 0
    assert -momentum * graph_position - acoustic_phase == -14
    assert momentum * graph_position - abs(momentum) * integral == -7


def check_harmonic_coefficient():
    # A unit-integral two-sample fixture for the leading row, padded to rank five.
    zero = Fraction(0)
    two_rows = ((Fraction(3, 5), Fraction(4, 5), zero, zero, zero),
                (Fraction(3, 5), Fraction(-4, 5), zero, zero, zero))
    assert all(sum(entry**2 for entry in row) == 1 for row in two_rows)
    average_row = tuple((at_first + at_second) / 2 for at_first, at_second in zip(*two_rows))
    assert average_row == (Fraction(3, 5), 0, 0, 0, 0)
    spacing = Fraction(3)
    coefficient = sum(entry**2 for entry in average_row) / spacing
    assert coefficient == Fraction(3, 25)

    def cutoff_variance(cutoff):
        return sum(coefficient / n for n in range(1, cutoff + 1))

    assert cutoff_variance(8) == Fraction(2283, 7000)
    for cutoff in (8, 16, 32, 64):
        doubling_increment = cutoff_variance(2 * cutoff) - cutoff_variance(cutoff)
        assert coefficient / 2 < doubling_increment < coefficient


if __name__ == "__main__":
    check_cones_and_phase()
    check_harmonic_coefficient()
    print("Common cone, oriented contraction, graph phase and harmonic coefficient verified.")
