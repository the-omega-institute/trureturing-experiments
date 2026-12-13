"""Exact axis moments and channel endpoints for fixed-probability reset simulators."""
from fractions import Fraction as Q
import json


def pauli_weights(x, y, z):
    return tuple((1 + sign_x * x + sign_y * y + sign_z * z) / 4
                 for sign_x, sign_y, sign_z in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))


def three_labels():
    # Store x and the rational coefficient of sqrt(3) in y.
    axes = ((Q(1), Q(0)), (Q(-1, 2), Q(1, 2)), (Q(-1, 2), Q(-1, 2)))
    probability = Q(1, 3)
    assert all(x**2 + 3*y**2 == 1 for x, y in axes)
    reset = tuple(probability * sum(column) for column in zip(*axes))
    assert reset == (0, 0)
    xy_over_sqrt_three = probability * sum(x*y for x, y in axes)
    assert xy_over_sqrt_three == 0
    planar_diagonal = (
        probability * sum(x**2 for x, _ in axes),
        probability * sum(3*y**2 for _, y in axes),
        0,
    )
    assert planar_diagonal == (Q(1, 2), Q(1, 2), 0)
    choi = pauli_weights(*planar_diagonal)
    assert choi == (Q(1, 2), Q(1, 4), Q(1, 4), 0)
    return {"label_probabilities": (probability,) * 3, "endpoint_choi_spectrum": choi,
            "planar_diagonal_before_rotation": planar_diagonal}


def two_labels():
    first = (Q(1, 2), Q(1, 2), Q(0))
    opposite = tuple(-component for component in first)
    assert tuple((a+b)/2 for a, b in zip(first, opposite)) == (0, 0, 0)
    for branch in (first, opposite):
        weights = pauli_weights(*branch)
        assert min(weights) == 0 and sum(weights) == 1
    endpoint = tuple((a*a+b*b)/2 for a, b in zip(first, opposite))
    assert endpoint == (Q(1, 4), Q(1, 4), 0)

    return {"label_probabilities": (Q(1, 2), Q(1, 2)),
            "planar_diagonal_before_rotation": endpoint}


def rational_anisotropic_frame():
    h = Q(3, 5)
    transverse = Q(4, 5)
    samples = (
        (Q(3, 8), Q(1), Q(0)),
        (Q(5, 16), -h, transverse),
        (Q(5, 16), -h, -transverse),
    )
    assert all(x*x + y*y == 1 and p > 0 for p, x, y in samples)
    assert sum(p for p, _, _ in samples) == 1
    assert sum(p*x for p, x, _ in samples) == sum(p*y for p, _, y in samples) == 0
    assert sum(p*x*y for p, x, y in samples) == 0
    diagonal = (sum(p*x*x for p, x, _ in samples),
                sum(p*y*y for p, _, y in samples), 0)
    assert diagonal == (h, 1-h, 0)
    assert pauli_weights(*diagonal) == (Q(1, 2), Q(3, 10), Q(1, 5), 0)
    return {"label_probabilities": tuple(p for p, _, _ in samples),
            "planar_diagonal_before_rotation": diagonal}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    print(json.dumps({"three_labels": three_labels(), "two_labels": two_labels(),
                      "rational_anisotropic_frame": rational_anisotropic_frame()},
                     default=str, sort_keys=True, separators=(",", ":"), allow_nan=False))
