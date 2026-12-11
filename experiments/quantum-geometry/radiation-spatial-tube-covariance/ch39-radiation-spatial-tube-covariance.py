"""Replay the fixed spatial tube guard and the two-shell Wick threshold."""

from fractions import Fraction as Q


def unit_bump_primitive(x):
    """Integral from zero of 30*x**2*(1-x)**2, supported in [0, 1]."""
    x = min(Q(1), max(Q(0), x))
    return 10 * x**3 - 15 * x**4 + 6 * x**5


def hidden_primitive(q):
    return unit_bump_primitive(q + 1) - unit_bump_primitive(q + 2)


def visible_primitive(q):
    return unit_bump_primitive(2 * (q - Q(5, 4)))


def covariance(first, second, primitive):
    """Conformal sample with F=0, for points on one spatial axis."""
    s, y = first
    t, x = second
    distance = abs(x - y)
    if distance == 0:
        raise ValueError("the replay uses separated events")
    lower = (s + t - distance) / 2
    upper = (s + t + distance) / 2
    return (primitive(upper) - primitive(lower)) / distance


def travel_bound(onset, radius, speed, exterior_time):
    """Join two boundary points at speed V, then propagate outside at speed 1."""
    start = (onset, -radius)
    exit_time = 2 * radius / speed
    end = (onset + exit_time + exterior_time, radius + exterior_time)
    if exterior_time < 0 or speed < 1:
        raise ValueError("invalid travel-time fixture")
    return start, end


def test_guard(onset, radius):
    threshold = onset - radius
    for speed in (Q(1), Q(3), Q(100)):
        for exterior_time in (Q(0), Q(13), Q(10**6)):
            first, second = travel_bound(onset, radius, speed, exterior_time)
            s, y = first
            t, x = second
            lower = (s + t - abs(x - y)) / 2
            assert lower == threshold + radius / speed
            assert covariance(first, second, hidden_primitive) == 0

            corner = 2 * radius / speed
            sample_times = (Q(0), corner / 2, corner, 3 * corner / 2)
            for elapsed in sample_times:
                excursion = min(2 * radius, speed * elapsed) - elapsed
                assert excursion <= 2 * radius * (1 - 1 / speed)

            nearby = (t + radius / (2 * speed), x + radius / speed)
            lower_nearby = (s + nearby[0] - abs(nearby[1] - y)) / 2
            assert lower_nearby == lower - radius / (4 * speed)
            assert lower_nearby > threshold
            assert covariance(first, nearby, hidden_primitive) == 0


def test_hidden_sample():
    time = Q(4)
    local = covariance((time, Q(-2)), (time, Q(2)), hidden_primitive)
    distant = covariance((time, Q(-9, 2)), (time, Q(9, 2)), hidden_primitive)
    assert hidden_primitive(Q(-3)) == hidden_primitive(Q(1)) == 0
    assert local == 0 and distant == Q(1, 18)
    return local, distant


def test_compensated_visible_sample():
    time, radius = Q(25, 8), Q(15, 8)
    vertex_time = time + radius
    target_left, target_right = (time, -radius), (time, radius)
    pairing = covariance(target_left, target_right, visible_primitive)
    assert pairing == Q(4, 15)
    for shell in (Q(1, 8), Q(1, 32), Q(1, 128)):
        shell_time = vertex_time - shell
        left_trace = ((1 / time, target_left), (-1 / shell_time, (shell_time, -shell)))
        right_trace = ((1 / time, target_right), (-1 / shell_time, (shell_time, shell)))
        result = 2 * sum(
            left_weight * right_weight * covariance(left, right, visible_primitive)
            for left_weight, left in left_trace
            for right_weight, right in right_trace
        )
        assert result == Q(512, 9375)
    return result


def main():
    onset, radius = Q(3), Q(2)
    test_guard(onset, radius)
    local, distant = test_hidden_sample()
    mixed = test_compensated_visible_sample()
    print(f"Sharp pairing threshold: {onset - radius}")
    print(f"Fixed-tube and distant conformal covariances: {local}, {distant}")
    print(f"Compensated mixed Wick derivative in the visible interval: {mixed}")


if __name__ == "__main__":
    main()
