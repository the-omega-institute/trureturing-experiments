"""Rational check of the relocated auxiliary cones and time-slot map."""

from fractions import Fraction


G = (-1, 1, 1, 1)


def cone(speed, covector):
    tau, *spatial = covector
    return sum(k * k for k in spatial) - (tau / speed) ** 2


def gauge_condition(metric_diagonal, covector, variation):
    trace = sum(a * variation[i][i] for i, a in enumerate(metric_diagonal))
    return tuple(
        G[mu] * (sum(a * covector[i] * variation[i][mu]
                     for i, a in enumerate(metric_diagonal)) - covector[mu] * trace / 2)
        for mu in range(4)
    )


def metric_gauge_variation(covector, gauge_vector):
    return tuple(tuple(
        covector[i] * G[j] * gauge_vector[j] + covector[j] * G[i] * gauge_vector[i]
        for j in range(4)) for i in range(4))


def check_metric_cone():
    physical = (Fraction(3, 5), Fraction(5, 8))
    tilde = Fraction(3, 4)
    hat = Fraction(7, 8)
    metric = Fraction(1)
    speeds = (*physical, tilde, hat, metric)
    assert max(physical) < tilde < hat < metric
    spatial = (Fraction(3, 5), Fraction(4, 5), 0)
    for speed in speeds:
        assert cone(speed, (speed, *spatial)) == 0
        for distinct in speeds:
            if distinct != speed:
                assert cone(distinct, (speed, *spatial)) != 0
    oblique_normal = (Fraction(1), Fraction(2, 5), Fraction(3, 5), Fraction(1, 7))
    assert all(cone(speed, oblique_normal) < 0 for speed in speeds)
    metric_null = (Fraction(1), *spatial)
    assert cone(metric, metric_null) == 0
    assert all(cone(speed, metric_null) < 0 for speed in speeds[:-1])
    return tilde


def check_initial_gauge_slots(tilde):
    diagonal = (-1 / tilde**2, 1, 1, 1)
    normal = (Fraction(1), 0, 0, 0)
    factor = cone(tilde, normal)
    assert factor < 0
    for coordinate in range(4):
        vector = tuple(int(i == coordinate) for i in range(4))
        variation = metric_gauge_variation(normal, vector)
        assert all(variation[i][j] == 0 for i in range(1, 4) for j in range(1, 4))
        assert gauge_condition(diagonal, normal, variation) == tuple(factor * v for v in vector)


if __name__ == "__main__":
    check_initial_gauge_slots(check_metric_cone())
    print("Separated submetric sheets, oblique normals and all four gauge velocities verified.")
