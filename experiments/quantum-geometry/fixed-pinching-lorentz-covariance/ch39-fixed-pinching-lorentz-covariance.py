"""Check fixed-basis pinching and rational spin boosts in eight dimensions."""

from fractions import Fraction as Q

DIM = 8
HALF = Q(1, 2)


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in range(DIM)) for i in range(DIM))


def product(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def trace(value):
    return sum(value[i][i] for i in range(DIM))


def pure(seed):
    norm_squared = sum(amplitude**2 for amplitude in seed)
    return matrix(lambda i, j: Q(seed[i] * seed[j], norm_squared))


def project(index):
    return pure(tuple(int(i == index) for i in range(DIM)))


def pinch(state, eta):
    return matrix(lambda i, j: state[i][j] if i == j else (1 - eta) * state[i][j])


def congruence(frame, state):
    # The replay uses real rational matrices, so the adjoint is the transpose.
    return product(frame, product(state, tuple(zip(*frame))))


def frame_action(frame, state):
    image = congruence(frame, state)
    weight = trace(image)
    assert weight > 0
    return matrix(lambda i, j: Q(image[i][j], weight))


def orders(frame, state, eta):
    return pinch(frame_action(frame, state), eta), frame_action(frame, pinch(state, eta))


def check_monomial_controls():
    states = (
        project(0),
        pure((1, 0, 1, 1, -2, 1, 0, 1)),
        matrix(lambda i, j: Q(i + 1, 36) if i == j else 0),
    )
    frames = (
        matrix(lambda i, j: int(i == j)),
        matrix(lambda i, j: int(i == DIM - 1 - j)),
        matrix(lambda i, j: (-1)**j * (j + 1) if i == (j + 1) % DIM else 0),
    )
    for state in states:
        for frame in frames:
            for eta in (Q(1, 3), HALF, Q(1)):
                before, after = orders(frame, state, eta)
                assert before == after
                assert trace(congruence(frame, state)) == trace(congruence(frame, pinch(state, eta)))
    print("Identity, permutation and signed unequal-scale monomial controls commute.")


def spin_boost(ray_parameter):
    a = (ray_parameter + 1 / ray_parameter) / 2
    b = (ray_parameter - 1 / ray_parameter) / 2
    assert a * a - b * b == 1
    frame = matrix(lambda i, j: (a if i == j else b) if i % 4 == j % 4 else 0)
    return frame, a, b


def spin_x_expectation(state):
    return sum(state[i][i ^ 4] for i in range(DIM))


def check_boost_ray():
    basis = project(0)
    other_basis = project(3)
    states = (
        basis,
        pure((1, 0, 0, 0, 0, 1, 0, 0)),
        pure((1, 2, 0, 0, 3, 1, 0, 0)),
        pure((1, 0, 0, 0, -1, 0, 0, 0)),
        pure((1, 0, 0, 0, 1, 0, 0, 0)),
        matrix(lambda i, j: (basis[i][j] + other_basis[i][j]) / 2),
    )
    for ray_parameter in (Q(1), Q(5, 4), Q(3), Q(7), Q(1, 3)):
        frame, a, b = spin_boost(ray_parameter)
        first, second = orders(frame, basis, Q(0))
        assert first == second
        t = 2 * a * b / (a * a + b * b)
        assert t == (ray_parameter**4 - 1) / (ray_parameter**4 + 1)
        for eta in (HALF, Q(1)):
            delta = 1 - eta
            for state in states:
                x = spin_x_expectation(state)
                first, second = orders(frame, state, eta)
                first_x = spin_x_expectation(first)
                second_x = spin_x_expectation(second)
                assert first_x == delta * (x + t) / (1 + t * x)
                assert second_x == (delta * x + t) / (1 + delta * t * x)
                denominator = (1 + t * x) * (1 + delta * t * x)
                assert denominator > 0
                assert second_x - first_x == eta * t * (
                    1 + delta * (1 - t * t) * x * x / denominator
                )
                assert abs(second_x - first_x) / 2 >= eta * abs(t) / 2

            first, second = orders(frame, basis, eta)
            difference = matrix(lambda i, j: second[i][j] - first[i][j])
            off_diagonal = eta * t / 2
            assert difference == matrix(
                lambda i, j: off_diagonal if (i, j) in ((0, 4), (4, 0)) else 0
            )
            # This block has eigenvalues of opposite sign with magnitude |c|.
            assert abs(difference[0][4]) == eta * abs(t) / 2

    frame, a, b = spin_boost(Q(3))
    first, second = orders(frame, basis, HALF)
    assert (a, b) == (Q(5, 3), Q(4, 3))
    assert abs(second[0][4] - first[0][4]) == Q(10, 41)
    print("The rational spin boost has minimum trace-distance defect 10/41 at eta = 1/2.")


def check_pinched_family_refit():
    seed = (1, 1, 0, 0, 0, 0, 0, 0)
    state = pinch(pure(seed), HALF)
    transverse = matrix(lambda i, j: 1 if i == j else HALF if i == j ^ 4 else 0)
    diagonal = matrix(lambda i, j: 1 + HALF * (1 if i < 4 else -1) if i == j else 0)
    assert trace(congruence(transverse, state)) == Q(5, 4)
    image = frame_action(transverse, state)
    support = tuple(i for i in range(DIM) if image[i][i] > 0)
    assert support == (0, 1, 4, 5)
    block = tuple(tuple(image[i][j] for j in support) for i in support)
    assert block == (
        (Q(2, 5), Q(1, 5), Q(1, 5), Q(1, 10)),
        (Q(1, 5), Q(2, 5), Q(1, 10), Q(1, 5)),
        (Q(1, 5), Q(1, 10), Q(1, 10), Q(1, 20)),
        (Q(1, 10), Q(1, 5), Q(1, 20), Q(1, 10)),
    )
    assert image[0][4]**2 == image[0][0] * image[4][4]
    assert image[0][1]**2 == image[0][0] * image[1][1] / 4
    residual = image[0][4]**2 * image[1][1] - image[0][1]**2 * image[4][4]
    assert residual == Q(3, 250)
    assert 2 * image[0][4] == 2 * image[0][1] == Q(2, 5)

    assert frame_action(diagonal, state) == state
    general_seed = (1, 1, 0, 0, 1, 1, 0, 0)
    diagonal_seed = (3, 3, 0, 0, 1, 1, 0, 0)
    assert frame_action(diagonal, pinch(pure(general_seed), HALF)) == pinch(
        pure(diagonal_seed), HALF
    )
    print("Refitting the seed and pinching strength fails for the transverse filter.")
    print("The occupied-pair squared coherence ratios are 1 and 1/4.")


def check_optimal_pair_preparations():
    cycle = tuple((i, (i + 1) % DIM) for i in range(DIM))
    path = cycle[:-1]
    assert len({frozenset(pair) for pair in cycle}) == DIM
    assert all(sum(i in edge for edge in cycle) == 2 for i in range(DIM))
    assert sum(0 in edge for edge in path) == 1

    def pair_seed(j, k):
        return tuple(int(i == j or i == k) for i in range(DIM))

    for eta, shear, signed_seed, fitted_eta in (
        (HALF, -1, (1, -1), HALF),
        (Q(1), Q(4, 3), (3, 5), Q(1, 5)),
    ):
        frame = matrix(lambda i, j: 1 if i == j else shear if (i, j) == (1, 0) else 0)
        inverse = matrix(lambda i, j: 1 if i == j else -shear if (i, j) == (1, 0) else 0)
        assert product(frame, inverse) == matrix(lambda i, j: int(i == j))
        for j, k in path:
            state = pinch(pure(pair_seed(j, k)), eta)
            actual = frame_action(frame, state)
            expected = (
                pinch(pure((*signed_seed, 0, 0, 0, 0, 0, 0)), fitted_eta)
                if (j, k) == (0, 1) else state
            )
            assert actual == expected
        state = pinch(pure(pair_seed(DIM - 1, 0)), eta)
        actual = frame_action(frame, state)
        assert tuple(i for i in range(DIM) if actual[i][i] > 0) == (0, 1, DIM - 1)

    print("The eight-cycle has two tests per slot. A rational shear passes the shortened path.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_monomial_controls()
    check_boost_ray()
    check_pinched_family_refit()
    check_optimal_pair_preparations()
