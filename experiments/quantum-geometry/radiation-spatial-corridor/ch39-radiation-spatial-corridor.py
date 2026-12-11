"""Exact late axial causal corridor for a trial with unbounded speeds."""

from fractions import Fraction as Q


def spatial_coordinate(exp_flat_coordinate):
    return (exp_flat_coordinate - 1 / exp_flat_coordinate) / 2


def null_speed(exp_flat_coordinate):
    return (exp_flat_coordinate + 1 / exp_flat_coordinate) / 2


def is_in_axial_past(source_exp_position, remaining_exp_time):
    """Axial causal relation in the pulled-back flat coordinates."""
    return 1 / remaining_exp_time <= source_exp_position <= remaining_exp_time


def cutoff(x, inner, outer):
    """Sample cutoff values with a plateau on the whole late corridor."""
    return max(Q(0), min(Q(1), (outer - abs(x)) / (outer - inner)))


def main():
    limit = Q(4)
    boundary = spatial_coordinate(limit)
    assert boundary == Q(15, 8)
    assert spatial_coordinate(1 / limit) == -boundary
    assert is_in_axial_past(limit, limit)
    assert is_in_axial_past(1 / limit, limit)
    assert not is_in_axial_past(limit + Q(1, 1000), limit)

    for remaining in (Q(1), Q(2), Q(3), limit):
        for exponential_position in (1 / remaining, Q(1), remaining):
            position = spatial_coordinate(exponential_position)
            assert is_in_axial_past(exponential_position, remaining)
            assert abs(position) <= boundary
            assert cutoff(position, Q(2), Q(3)) == cutoff(position, Q(2), Q(4)) == 1

    for exponential_position in (Q(6), Q(100), Q(10**6)):
        position = spatial_coordinate(exponential_position)
        speed = null_speed(exponential_position)
        assert speed > exponential_position / 2
        assert speed**2 == 1 + position**2
        assert not is_in_axial_past(exponential_position, limit)

    remote = spatial_coordinate(Q(7))
    assert remote > boundary
    assert cutoff(remote, Q(2), Q(3)) == 0
    assert cutoff(remote, Q(2), Q(4)) == Q(2, 7)
    print(f"Late axial corridor at time 4: [{-boundary}, {boundary}]")
    print(f"Cutoff values at a causally excluded point: 0, {Q(2, 7)}")


if __name__ == '__main__':
    main()
