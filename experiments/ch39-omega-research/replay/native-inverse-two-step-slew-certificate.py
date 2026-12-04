"""Replay the free-speed and rest-constrained common-arrival thresholds."""

from fractions import Fraction as Q
from itertools import product


def deficit_bounds(speed, terms=100):
    """Enclose d(speed) and its integral with positive binomial series."""
    square = speed * speed
    total = integral = Q(0)
    term = square / 2
    for degree in range(1, terms + 1):
        total += term
        integral += term * speed / (2 * degree + 1)
        term *= square * (2 * degree - 1) / (2 * degree + 2)
    tail = term / (1 - square)
    integral_tail = tail * speed / (2 * terms + 3)
    return (total, total + tail), (integral, integral + integral_tail)


def maximal_deficit(length, peak, slope):
    plateau_time = length / peak - peak / (2 * slope)
    assert plateau_time >= 0
    density, integral = deficit_bounds(peak)
    return tuple(plateau_time * value + area / slope for value, area in zip(density, integral, strict=True))


def free_arrival(length, cap, slope, peak):
    lower, upper = maximal_deficit(length, peak, slope)
    ramp_time = length / peak + peak / (2 * slope)
    thresholds = [(4 * length * length + budget * budget) / (2 * budget) for budget in (upper, lower)]
    assert thresholds[0] > max(ramp_time, 2 * length / cap)
    for threshold, budget in zip(thresholds, (upper, lower), strict=True):
        assert threshold * threshold - (threshold - budget) ** 2 == 4 * length * length
    return tuple(thresholds)


def rest_deficit(length, speed, slope):
    density, integral = deficit_bounds(speed)
    plateau_time = length / speed - speed / slope
    assert plateau_time >= 0
    return tuple(plateau_time * value + 2 * area / slope for value, area in zip(density, integral, strict=True))


def rest_arrival(length, cap, slope, target):
    """Bound the duration at which the minimized rest deficit hits target."""
    left, right = Q(0), cap
    assert target[0] > 0 and rest_deficit(length, right, slope)[0] > target[1]
    for _ in range(42):
        middle = (left + right) / 2
        lower, upper = rest_deficit(length, middle, slope)
        if upper < target[0]:
            left = middle
        else:
            assert lower > target[1]
            right = middle
    durations = tuple(length / speed + speed / slope for speed in (right, left))
    assert durations[0] > length / cap + cap / slope
    return durations


for length, cap in product((Q(1, 3), Q(1), Q(2)), (Q(2, 5), Q(3, 5), Q(4, 5))):
    transition = cap * cap / (2 * length)
    speeds = (cap / 3, cap / 2, cap, cap, cap)
    slopes = (transition / 9, transition / 4, transition, 4 * transition, 9 * transition)
    thresholds = [free_arrival(length, cap, slope, speed) for slope, speed in zip(slopes, speeds, strict=True)]
    assert all(first[0] > second[1] for first, second in zip(thresholds[:-1], thresholds[1:], strict=True))

    for slope in (4 * transition, 9 * transition):
        target = maximal_deficit(length, cap, slope / 2)
        ordinary_rest = rest_arrival(2 * length, cap, slope, target)
        stopped_half = rest_arrival(length, cap, slope, tuple(value / 2 for value in target))
        assert 2 * stopped_half[0] > ordinary_rest[1]
        assert ordinary_rest[0] > free_arrival(length, cap, slope, cap)[1]

print("45 exact free-speed brackets and 36 exact rest/stop brackets verified.")
