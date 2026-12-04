"""Exact checks for native steering of the registered four-pulse clock."""

from fractions import Fraction
import importlib.util
from itertools import product
from pathlib import Path

source = Path(__file__).with_name("zero-pis-four-call-clock-lattice.py")
spec = importlib.util.spec_from_file_location("clock", source)
clock = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clock)
I, J, K = clock.I, clock.J, clock.K
ZERO = (0, 0, 0, 0)
FIRST_THREE = {
    3: -1, 5: -2, 11: 1, 13: -2, 47: 4, 73: 2, 79: 1, 89: 4,
    97: -4, 131: -4, 151: -4, 191: -2, 263: -4, 313: -4, 367: -2,
    601: 4, 631: -2, 727: -2, 743: 2, 1151: -2, 6871: -2,
}
FOURTH = {
    2: -1, 3: 18, 7: -12, 17: -6, 47: -12, 73: -24, 727: 12,
    1063: 24, 3041: -12, 6079: -12, 8191: -12,
}
INDEPENDENT_FOURTH = {
    23: -1, 31: 1, 73: 1, 89: -1, 113: 1, 601: 1, 743: 1, 6079: -1, 9319: 1,
}
EXCHANGED_FOURTH = {
    23: 1, 31: -1, 97: 1, 113: -1, 223: 1, 263: -1, 601: -1,
    4663: 1, 5233: 1, 6079: 1, 7417: 1,
}
DEFAULT_PULSES = ((I, (1, 0)), (J, (-1, -1)), (K, (0, 1)), (J, (1, -1)))
SPLITS = (
    (1, (21, 33), (-15, -14), (42, 91)),
    (1, (3003, 39), (7, 8), (6006, 6006)),
    (0, (66, 78), (0, 1), (429, 66)),
    (1, (3003, 2730), (7, 8), (858, 11)),
)


def add_vectors(a, b):
    return tuple(x + y for x, y in zip(a, b))


def quaternion_product(a, b):
    r, s = a
    t, u = b
    multiply = clock.multiply
    return (
        add_vectors(multiply(r, t), clock.scale(multiply(s, u), 2)),
        add_vectors(multiply(r, u), multiply(s, t)),
    )


def inner(a, b):
    r, s = a
    t, u = b
    return (clock.dot(r, t) + 2 * clock.dot(s, u),
            clock.dot(r, u) + clock.dot(s, t))


def multiply(a, b):
    x, y = a
    z, w = b
    return x * z + 2 * y * w, x * w + y * z


def divide(a, b):
    z, w = b
    p, q = multiply(a, (z, -w))
    norm = z * z - 2 * w * w
    return Fraction(p, norm), Fraction(q, norm)


def positive(a):
    x, y = a
    if x <= 0:
        return y > 0 and 2 * y * y > x * x
    return y >= 0 or x * x > 2 * y * y


def overlap_numerator(state, gate):
    numerator = inner(state, tuple(gate.numerator(x) for x in state))
    denominator = tuple(4 * t for t in inner(state, state))
    complement = tuple(d - n for d, n in zip(denominator, numerator))
    if positive(numerator) and positive(complement):
        return numerator
    return None


def mounts(gate, axis):
    left = gate.left
    return clock.multiply(clock.multiply(clock.conjugate(left), I), left) == clock.scale(axis, 4)


def ratios(before, after, axis, *, require_mount):
    for gate in clock.GATES:
        if require_mount and not mounts(gate, axis):
            continue
        # The reversed exit has the same overlap as mounting the output.
        overlaps = [overlap_numerator(state, gate) for state in (*before, *after)]
        if all(overlap is not None for overlap in overlaps):
            minus_in, plus_in, minus_out, plus_out = overlaps
            yield divide(multiply(minus_in, minus_out), multiply(plus_in, plus_out)), gate.address


def pulse_positions(*, include_i=False, forward=DEFAULT_PULSES):
    states = [clock.register.endpoint.INITIAL] * 2
    for stage, row in enumerate(clock.equal_clock_witness()["stages"], 1):
        mounted = [clock.follow([clock.GATES_BY_ADDRESS[x] for x in row["entrance"]], s)[0]
                   for s in states]
        before = [(state, ZERO) for state in mounted]
        inverse = row["direction"] < 0
        pulses = [(axis, (-u, -v)) for axis, (u, v) in reversed(forward)] if inverse else forward
        positions = []
        for axis, (u, v) in pulses:
            after = [
                quaternion_product((add_vectors(clock.ONE, clock.scale(axis, u * mark)),
                                    clock.scale(axis, v * mark)), state)
                for mark, state in zip((-1, 1), before)
            ]
            if include_i or axis != I:
                positions.append((before, after, axis))
            before = after
        called = []
        for mark, state in zip((-1, 1), mounted):
            endpoint = (-mark, 1, 1 - mark, 1 + mark)
            called.append(clock.multiply(clock.conjugate(endpoint) if inverse else endpoint, state))
        assert any(before == [(ZERO, clock.scale(x, sense * 2)) for x in called]
                   for sense in (-1, 1))
        states = [clock.follow([clock.GATES_BY_ADDRESS[x] for x in row["exit"]], s)[0]
                  for s in called]
        if stage == 3:
            minus, plus = states
            inverse_norm = Fraction(1, clock.register.norm(minus))
            body = clock.scale(clock.multiply(clock.conjugate(minus), plus), inverse_norm)
            world = clock.scale(clock.multiply(plus, clock.conjugate(minus)), inverse_norm)
            assert body == tuple(Fraction(x, 49) for x in (0, 40, -15, 24))
            assert world == tuple(Fraction(x, 3) for x in (0, -1, 2, 2))
            for word, target in (((3, 5), plus), ((3, 10010), minus)):
                image, overlaps = clock.follow([clock.GATES_BY_ADDRESS[g] for g in word], minus)
                assert image == target and overlaps == [Fraction(2, 3)] * 2
        yield positions


def verify(positions):
    identity = (1, 0)
    stage_sets = []
    for stage, placement in enumerate(positions, 1):
        stage_ratios = {identity}
        for before, after, axis in placement:
            choices = dict(ratios(before, after, axis, require_mount=True))
            assert choices
            stage_ratios = {multiply(a, b) for a, b in product(stage_ratios, choices)}
        stage_sets.append(stage_ratios)
        print(f"stage {stage}: {len(stage_ratios)} distinct complete ratios")
    assert identity not in stage_sets[3]
    assert not any(divide(identity, multiply(a, b)) in stage_sets[2]
                   for a, b in product(*stage_sets[:2]))
    print("Clock equality fails at stage 3 and independently fails across stage 4.")


def norm_valuation(ratio, weights):
    a, b = ratio
    norm = abs(a * a - 2 * b * b)
    return sum(weight * clock.register.valuation(norm, prime)
               for prime, weight in weights.items())


def check_valuation(positions, weights):
    return [min(norm_valuation(ratio, weights)
                for ratio, _ in ratios(before, after, axis, require_mount=False))
            for before, after, axis in positions]


def verify_arbitrary_lengths(positions):
    first = check_valuation([pulse for stage in positions[:3] for pulse in stage], FIRST_THREE)
    fourth = check_valuation(positions[3], FOURTH)
    assert first == [0, 2, 0, 0, 0, 0, 0, 0, 0]
    assert fourth == [12, 0, 0]
    print(f"Arbitrary-length reversed steering. First three stages minima {first}.")
    print(f"Fourth stage minima {fourth}.")


def verify_independent_fourth_stage(positions, weights):
    minima = []
    for before, after, _ in positions:
        for states in (before, after):
            values = []
            for gate in clock.GATES:
                minus, plus = (overlap_numerator(s, gate) for s in states)
                if minus is not None and plus is not None:
                    values.append(norm_valuation(divide(minus, plus), weights))
            minima.append(min(values))
    assert minima == [0, 0, 0, 1, 1, 0, 0, 0]
    return minima


def intermediate(before, axis, numerator):
    return [quaternion_product(((16, *clock.scale(axis[1:], numerator * mark)), ZERO), state)
            for mark, state in zip((-1, 1), before)]


def certify_interval(gate, lower, upper):
    for a, b in zip(lower, upper):
        image_a = tuple(gate.numerator(q) for q in a)
        image_b = tuple(gate.numerator(q) for q in b)
        # Twice the middle Bernstein coefficients of overlap and complement.
        cross = add_vectors(inner(a, image_b), inner(b, image_a))
        complement = tuple(8 * t - c for t, c in zip(inner(a, b), cross))
        assert overlap_numerator(a, gate) and overlap_numerator(b, gate)
        assert positive(cross) and positive(complement)


def overlap_ratio(states, gate):
    minus, plus = (overlap_numerator(state, gate) for state in states)
    assert minus is not None and plus is not None
    return divide(minus, plus)


def fixed_ratio(positions, addresses):
    ratio = (1, 0)
    for (incoming, outgoing, axis), address in zip(positions, addresses, strict=True):
        gate = clock.GATES_BY_ADDRESS[address]
        assert mounts(gate, axis)
        ratio = multiply(ratio, multiply(overlap_ratio(incoming, gate),
                                         overlap_ratio(outgoing, gate)))
    return ratio


def verify_split(stage, placement, witness, prefix=(1, 0)):
    split, addresses, bracket, others = witness
    before, after, axis = placement[split]
    first, second = (clock.GATES_BY_ADDRESS[g] for g in addresses)
    assert mounts(first, axis) and mounts(second, axis)
    a, b = (Fraction(x, 16) for x in bracket)
    inverse_tangents = ((-1, 1), (0, -1), (1, 1))
    forward_tangents = tuple(angle for axis, angle in DEFAULT_PULSES if axis != I)
    original = (inverse_tangents if stage % 2 else forward_tangents)[split]
    if positive(original):
        assert 0 <= a < b and positive((original[0] - b, original[1]))
    else:
        assert a < b <= 0 and positive((a - original[0], -original[1]))
    lower, upper = (intermediate(before, axis, n) for n in bracket)
    certify_interval(first, lower, upper)
    certify_interval(second, lower, upper)
    ends = multiply(overlap_ratio(before, first), overlap_ratio(after, second))
    uncut = [p for i, p in enumerate(placement) if i != split]
    factor = multiply(prefix, multiply(ends, fixed_ratio(uncut, others)))
    signs = []
    for endpoint in (lower, upper):
        ratio = multiply(factor, multiply(overlap_ratio(endpoint, first),
                                           overlap_ratio(endpoint, second)))
        difference = ratio[0] - 1, ratio[1]
        assert difference != (0, 0)
        signs.append(1 if positive(difference) else -1)
    assert signs[0] == -signs[1]
    print(f"Stage {stage}: acute five-pulse root in ({a}, {b}); signs {signs}.")


def verify_eighteen_pulses(positions):
    print("Four, four, five, five pulses with no extra spectral exposure.")
    prefix = multiply(fixed_ratio(positions[0], (1, 3, 42)),
                      fixed_ratio(positions[1], (13, 21, 91)))
    verify_split(3, positions[2], (0, (13, 13), (0, 1), (3, 462)), prefix)
    verify_split(4, positions[3], SPLITS[3])


if __name__ == "__main__":
    positions = list(pulse_positions())
    verify(positions)
    verify_arbitrary_lengths(positions)
    for (repeat_axis, middle_axis, weights), sense in product(
        ((J, K, INDEPENDENT_FOURTH), (K, J, EXCHANGED_FOURTH)), (-1, 1)
    ):
        forward = ((I, (1, 0)), (repeat_axis, (-1, -sense)), (middle_axis, (0, sense)),
                   (repeat_axis, (1, -sense)))
        fourth = list(pulse_positions(include_i=True, forward=forward))[3]
        minima = verify_independent_fourth_stage(fourth, weights)
        print(f"Fourth stage for repeated axis {repeat_axis}, radical sign {sense}: "
              f"leg minima {minima}")
    for stage, (placement, witness) in enumerate(zip(positions, SPLITS), 1):
        verify_split(stage, placement, witness)
    verify_eighteen_pulses(positions)
