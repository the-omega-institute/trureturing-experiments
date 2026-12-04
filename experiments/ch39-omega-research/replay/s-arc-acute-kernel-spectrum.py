from fractions import Fraction as Q
from itertools import product


def mul(first, second):
    size = len(first)
    return [
        [sum(first[i][k] * second[k][j] for k in range(size)) for j in range(size)]
        for i in range(size)
    ]


def signed_cycle(signs, shift):
    return [[signs[i] if j == (i - shift) % 3 else 0 for j in range(3)] for i in range(3)]


def key(matrix):
    return tuple(tuple(row) for row in matrix)


rotations = [
    signed_cycle(signs, shift)
    for signs in product((-1, 1), repeat=3)
    if signs[0] * signs[1] * signs[2] == 1
    for shift in range(3)
]
rotation_indices = {key(matrix): i for i, matrix in enumerate(rotations)}
generator = signed_cycle((1, 1, 1), 1)
flip = signed_cycle((-1, 1, -1), 0)
other_generator = mul(mul(flip, generator), flip)


def transition(alpha):
    beta = 1 - alpha
    result = [[Q(0)] * 12 for _ in rotations]
    for i, rotation in enumerate(rotations):
        for step, weight in (
            (generator, alpha / 2),
            (mul(generator, generator), alpha / 2),
            (other_generator, beta / 2),
            (mul(other_generator, other_generator), beta / 2),
        ):
            j = rotation_indices[key(mul(rotation, step))]
            result[i][j] += weight
    return result


def check_traces(alpha):
    operator = transition(alpha)
    assert all(sum(row) == 1 for row in operator)
    assert key(operator) == tuple(zip(*operator))
    beta = 1 - alpha
    pair_product = 2 * alpha * beta - Q(1, 2)
    previous, current = 2, Q(1, 2)
    power = operator
    for degree in range(1, 13):
        expected = 1 + 5 * Q(-1, 2) ** degree + 3 * current
        assert sum(power[i][i] for i in range(12)) == expected
        power = mul(power, operator)
        previous, current = current, current / 2 - pair_product * previous


if __name__ == "__main__":
    for weight in (Q(1, 2), Q(1, 4), Q(9, 10), Q(999, 1000)):
        check_traces(weight)
    print("Characteristic spectrum verified from the first twelve exact traces.")
