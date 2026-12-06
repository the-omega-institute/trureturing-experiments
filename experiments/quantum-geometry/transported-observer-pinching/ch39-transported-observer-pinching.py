"""Exact eight-dimensional comparisons for a transported observer and detector."""

from fractions import Fraction as Q

SIZE = 8


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in range(SIZE)) for i in range(SIZE))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def adjoint(value):
    # All coordinates in this replay are real rationals.
    return tuple(zip(*value))


def congruence(frame, value):
    return multiply(frame, multiply(value, adjoint(frame)))


def weighted_trace(metric, value):
    return sum(multiply(metric, value)[i][i] for i in range(SIZE))


def spin_block(entries):
    return matrix(lambda i, j: entries[i // 4][j // 4] if i % 4 == j % 4 else 0)


def rank_one(seed):
    norm_squared = sum(x * x for x in seed)
    return matrix(lambda i, j: Q(seed[i] * seed[j], norm_squared))


IDENTITY = matrix(lambda i, j: int(i == j))
COMPUTATIONAL = tuple(matrix(lambda i, j: int(i == j == k)) for k in range(SIZE))
BOOST = spin_block(((Q(5, 3), Q(4, 3)), (Q(4, 3), Q(5, 3))))
INVERSE_BOOST = spin_block(((Q(5, 3), Q(-4, 3)), (Q(-4, 3), Q(5, 3))))
ROTATION = spin_block(((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5))))


def pinching(detector, density, eta):
    blocks = tuple(congruence(projector, density) for projector in detector)
    return matrix(
        lambda i, j: (1 - eta) * density[i][j] + eta * sum(block[i][j] for block in blocks)
    )


def transform(metric, detector, density, frame, inverse):
    assert multiply(frame, inverse) == multiply(inverse, frame) == IDENTITY
    new_metric = congruence(adjoint(inverse), metric)
    new_detector = tuple(multiply(frame, multiply(projector, inverse)) for projector in detector)
    return new_metric, new_detector, congruence(frame, density)


def check_detector(metric, detector):
    assert matrix(lambda i, j: sum(p[i][j] for p in detector)) == IDENTITY
    zero = matrix(lambda i, j: 0)
    for i, p in enumerate(detector):
        assert multiply(adjoint(p), metric) == multiply(metric, p)
        for j, q in enumerate(detector):
            assert multiply(p, q) == (p if i == j else zero)


def probabilities(metric, detector, density):
    result = tuple(weighted_trace(metric, congruence(p, density)) for p in detector)
    assert all(p >= 0 for p in result)
    assert sum(result) == weighted_trace(metric, density) == 1
    return result


def check_covariance(metric, detector, density, frame, inverse):
    new_metric, new_detector, new_density = transform(metric, detector, density, frame, inverse)
    check_detector(new_metric, new_detector)
    assert probabilities(metric, detector, density) == probabilities(
        new_metric, new_detector, new_density
    )
    for eta in (Q(0), Q(1, 2), Q(1)):
        first = congruence(frame, pinching(detector, density, eta))
        second = pinching(new_detector, new_density, eta)
        assert first == second
        assert weighted_trace(new_metric, second) == 1
    return new_metric, new_detector, new_density


def euclidean_normalize(value):
    weight = weighted_trace(IDENTITY, value)
    return matrix(lambda i, j: Q(value[i][j], weight))


def check_euclidean_detectors(basis, correlated):
    raised = euclidean_normalize(congruence(BOOST, basis))
    fixed = pinching(COMPUTATIONAL, raised, Q(1, 2))
    assert raised[0][4] - fixed[0][4] == Q(10, 41)
    gram = multiply(adjoint(BOOST), BOOST)
    assert gram[0][4] == Q(40, 9)

    scale = spin_block(((Q(2), 0), (0, Q(1, 2))))
    rotation_scale = multiply(ROTATION, scale)
    target = tuple(congruence(ROTATION, projector) for projector in COMPUTATIONAL)
    assert target != COMPUTATIONAL
    check_detector(IDENTITY, target)
    assert multiply(adjoint(rotation_scale), rotation_scale) == multiply(scale, scale)
    eta = Q(1, 2)
    pinched_source = pinching(COMPUTATIONAL, correlated, eta)
    first = euclidean_normalize(congruence(rotation_scale, pinched_source))
    raised = euclidean_normalize(congruence(rotation_scale, correlated))
    second = pinching(target, raised, eta)
    assert first == second


def run():
    basis = COMPUTATIONAL[0]
    correlated = rank_one((3, 0, 1, 0, 2, 0, 0, 1))
    metric, detector, density = check_covariance(
        IDENTITY, COMPUTATIONAL, correlated, BOOST, INVERSE_BOOST
    )
    assert (metric[0][0], metric[0][4]) == (Q(41, 9), Q(-40, 9))
    assert detector[0] != adjoint(detector[0])
    assert multiply(ROTATION, BOOST) != multiply(BOOST, ROTATION)
    sequential = check_covariance(metric, detector, density, ROTATION, adjoint(ROTATION))
    combined = check_covariance(
        IDENTITY, COMPUTATIONAL, correlated,
        multiply(ROTATION, BOOST), multiply(INVERSE_BOOST, adjoint(ROTATION)),
    )
    assert sequential == combined
    check_euclidean_detectors(basis, correlated)

    # This rest-frame spin rotation fixes the inner product but moves a detector line.
    assert congruence(adjoint(ROTATION), IDENTITY) == IDENTITY
    assert congruence(ROTATION, basis) not in COMPUTATIONAL
    print("Transported metric and detector preserve probabilities, trace, and pinching.")
    print("Direct and successive transformations agree for the noncommuting boost and rotation.")
    print("The Euclidean boost keeps the 10/41 defect and has Gram entry 40/9.")
    print("An orthogonal-column Euclidean control passes with a rotated detector.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    run()
