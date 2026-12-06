"""Exact scalar exchange for the finite staggered period-six fixture."""

from fractions import Fraction as Q
from itertools import permutations


PERIOD = 6
SPACING = (1, 3, 3, 3)
SIGN = (-1, 1, 1, 1)
AXES = range(4)
LEGS = ((1, 2, 2, 2), (1, -2, -2, -2), (-1, -2, -2, 2), (-1, 2, 2, -2))
HALF_SINE_SQUARE = (0, Q(1, 4), Q(3, 4), 1, Q(3, 4), Q(1, 4))
EVEN_HALF_SINE = {0: 0, 2: 1, 4: 1, 6: 0, 8: -1, 10: -1}


def metric_entry(mu, nu):
    return SIGN[mu] if mu == nu else 0


def matrix(entry):
    return tuple(tuple(entry(mu, nu) for nu in AXES) for mu in AXES)


def minkowski(left, right):
    return sum(SIGN[mu] * left[mu] * right[mu] for mu in AXES)


def trace(tensor):
    return sum(SIGN[mu] * tensor[mu][mu] for mu in AXES)


def contract(left, right):
    return sum(SIGN[mu] * SIGN[nu] * left[mu][nu] * right[mu][nu]
               for mu in AXES for nu in AXES)


def momentum_sum(left, right):
    return tuple(left[mu] + right[mu] for mu in AXES)


def half_sine_scaled(ticks):
    """sin(ticks*pi/6) divided by sqrt(3)/2 on the even ticks."""
    return EVEN_HALF_SINE[ticks % (2 * PERIOD)]


def shell_symbol_squared(momentum):
    return sum(
        SIGN[mu] * Q(4, SPACING[mu] ** 2) * HALF_SINE_SQUARE[momentum[mu] % PERIOD]
        for mu in AXES
    )


def pair_source(left, right):
    """Return the unwrapped R/sqrt(3) and the physical tensor in that phase basis."""
    output = momentum_sum(left, right)
    r = tuple(Q(half_sine_scaled(output[mu]), SPACING[mu]) for mu in AXES)
    b = tuple(Q(half_sine_scaled(left[mu] - right[mu]), 2 * SPACING[mu]) for mu in AXES)
    squared = 3 * minkowski(r, r)
    assert 3 * minkowski(r, b) == (shell_symbol_squared(left) - shell_symbol_squared(right)) / 2
    return r, matrix(lambda mu, nu: (3 * b[mu] * b[nu]
                  + (squared * metric_entry(mu, nu) - 3 * r[mu] * r[nu]) / 4))


def trace_reverse(tensor):
    tensor_trace = trace(tensor)
    return matrix(lambda mu, nu: tensor[mu][nu] - metric_entry(mu, nu) * tensor_trace / 2)


def divergence(r, tensor):
    return tuple(sum(SIGN[mu] * r[mu] * tensor[mu][nu] for mu in AXES) for nu in AXES)


def kinetic(r, metric):
    reversed_metric = trace_reverse(metric)
    w = divergence(r, reversed_metric)
    squared = 3 * minkowski(r, r)
    return matrix(lambda mu, nu: (squared * reversed_metric[mu][nu]
                  - 3 * (r[mu] * w[nu] + r[nu] * w[mu])
                  + 3 * metric_entry(mu, nu) * minkowski(r, w)))


def exchange(left, right):
    r, source = left
    opposite, other = right
    assert momentum_sum(r, opposite) == (0, 0, 0, 0)
    return (contract(source, other) - trace(source) * trace(other) / 2) / (3 * minkowski(r, r))


def rephased_source(left, right, turns):
    r, tensor = pair_source(left, right)
    shifted = tuple(left[mu] + PERIOD * turns[mu] for mu in AXES)
    signs = tuple((-1 if count % 2 else 1) for count in turns)
    expected_r = tuple(signs[mu] * r[mu] for mu in AXES)
    expected_tensor = matrix(lambda mu, nu: signs[mu] * signs[nu] * tensor[mu][nu])
    actual = pair_source(shifted, right)
    assert actual == (expected_r, expected_tensor)
    return actual


def folding_turns(left, right):
    output = momentum_sum(left, right)
    folded = tuple((value + PERIOD // 2) % PERIOD - PERIOD // 2 for value in output)
    return tuple((folded[mu] - output[mu]) // PERIOD for mu in AXES)


def check_channels():
    assert sum(Q(1, a * a) for a in SPACING[1:]) == Q(1, 3)
    assert all(shell_symbol_squared(leg) == 0 for leg in LEGS)
    assert tuple(sum(leg[mu] for leg in LEGS) for mu in AXES) == (0, 0, 0, 0)

    p, q, minus_u, minus_v = LEGS
    partitions = ((p, q, minus_u, minus_v), (p, minus_u, q, minus_v), (p, minus_v, q, minus_u))
    expected = (
        (-3, Q(95, 72), -2, Q(49, 216)),
        (Q(1, 3), Q(55, 72), Q(-1, 3), Q(17, 8)),
        (Q(2, 3), Q(5, 9), Q(-1, 6), Q(13, 16))
    )

    channel_values = []
    for channel, partition, target in zip(("s", "t", "u"), partitions, expected, strict=True):
        first, second, third, fourth = partition
        left = pair_source(first, second)
        right = pair_source(third, fourth)
        r, tensor = left
        opposite, other = right
        squared = 3 * minkowski(r, r)
        assert divergence(r, tensor) == divergence(opposite, other) == (0, 0, 0, 0)
        assert trace(tensor) == trace(other) == target[2]
        assert squared == target[0] != 0
        assert contract(tensor, other) == target[1]

        inverse = trace_reverse(matrix(lambda mu, nu: tensor[mu][nu] / squared))
        label = (Q(2, 3), -1, Q(1, 4), 2)
        shifted = matrix(lambda mu, nu: inverse[mu][nu] + r[mu] * label[nu] + r[nu] * label[mu])
        assert inverse != shifted
        assert kinetic(r, inverse) == kinetic(r, shifted) == tensor
        value = exchange(left, right)
        assert value == contract(inverse, other) == contract(shifted, other) == target[3]

        left_turns = folding_turns(first, second)
        right_turns = folding_turns(third, fourth)
        assert momentum_sum(left_turns, right_turns) == (0, 0, 0, 0)
        assert any(left_turns) == (channel in ("t", "u"))
        folded_left = rephased_source(first, second, left_turns)
        folded_right = rephased_source(third, fourth, right_turns)
        assert exchange(folded_left, folded_right) == value
        print(f"{channel}: R^2={squared}, saturated exchange={value}")
        channel_values.append(value)

    # An opposite reciprocal shift with a nonzero off-diagonal entry makes the
    # phase check sensitive to using the wrong representative at only one end.
    pair_left, pair_right = pair_source(p, q), pair_source(minus_u, minus_v)
    shifted_left = rephased_source(p, q, (0, 0, 0, 1))
    shifted_right = rephased_source(minus_u, minus_v, (0, 0, 0, -1))
    assert shifted_left[1][1][3] == -pair_left[1][1][3] != 0
    assert exchange(shifted_left, shifted_right) == exchange(pair_left, pair_right)
    assert exchange(shifted_left, pair_right) != exchange(pair_left, pair_right)

    stripped = sum(channel_values)
    polarized_pairing = sum(
        exchange(pair_source(first, second), pair_source(third, fourth))
        for first, second, third, fourth in permutations(LEGS)
    )
    assert stripped == Q(1367, 432)
    assert polarized_pairing == 8 * stripped
    assert -polarized_pairing / 8 == -Q(1367, 432)

    # The opposite pair of a real unit-amplitude cosine sources the deleted
    # metric mode even though each channel above survives the projection.
    zero, mean_tensor = pair_source(p, tuple(-value for value in p))
    assert zero == (0, 0, 0, 0)
    assert 2 * Q(1, 2) ** 2 * mean_tensor[0][0] == Q(3, 8)

    for mu in AXES:
        assert sum(half_sine_scaled(2 * leg[mu]) for leg in LEGS) == 0
    print(f"Stripped sum={stripped}, coefficient of kappa^2 M={-stripped}.")
    print("Both half-grid phases, the projected mean, and the invariant contact monomial verified.")


if __name__ == "__main__":
    check_channels()
