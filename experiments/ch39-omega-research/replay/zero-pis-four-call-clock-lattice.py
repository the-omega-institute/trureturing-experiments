"""Verify the four equal-clock exclusions by exact quaternion and integer arithmetic."""

from collections import deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
import importlib.util
import json

source = Path(__file__).with_name("zero-pis-signed-endpoint-register.py")
spec = importlib.util.spec_from_file_location("register", source)
register = importlib.util.module_from_spec(spec)
spec.loader.exec_module(register)

multiply = register.multiply
conjugate = register.conjugate
scale = register.scaled
dot = register.dot
ONE = register.ONE
I, J, K = (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
DIAGONAL = (0, 1, 1, 1)
SIGNS = tuple(product((-1, 1), repeat=3))
GATES = [register.fixed(*signs) for signs in product(SIGNS, repeat=2)]
KEYS = {gate.address: register.word_key((gate,)) for gate in GATES}
GATES_BY_ADDRESS = {gate.address: gate for gate in GATES}

FUNCTIONALS = (
    (J, (
        {11: -1, 13: -1, 37: -1, 131: -1},
        {2: -1, 3: -1, 5: -1, 7: -1, 19: -2, 47: -2},
    )),
    (scale(J, -1), (
        {2: -8, 3: -3, 5: -8, 7: 6, 13: 8, 19: 8, 37: -8,
         47: 8, 79: 8, 131: -8, 191: 8},
    )),
    (K, (
        {2: -3, 3: -5, 5: -3, 7: 1, 13: 5, 19: 5, 37: -5,
         47: -4, 79: -5, 131: -5, 191: 5},
    )),
    (scale(K, -1), (
        {11: -1, 13: -1, 47: 1, 131: -1},
        {2: -17, 3: -16, 5: -24, 7: -11, 19: -3, 79: -8},
    )),
)


@lru_cache(None)
def compose(first, second):
    left = multiply(first[0], second[0])
    right = multiply(first[1], second[1])
    sign = 1 if next(value for value in left if value) > 0 else -1
    return scale(left, sign), scale(right, sign)


@lru_cache(None)
def mount(action):
    left = action[0]
    return (multiply(multiply(conjugate(left), DIAGONAL), left),
            multiply(multiply(conjugate(left), I), left))


def even_direction(first, second):
    return next((0, *signs) for signs in SIGNS
                if signs[0] * signs[1] * signs[2] == 1
                and dot((0, *signs), first) == dot((0, *signs), second) == 1)


def one_stage(inputs, even, odd, direction):
    outgoing = []
    for mark, state in zip((-1, 1), inputs):
        action = multiply((1, *scale(odd[1:], mark)), even)
        outgoing.append(multiply(conjugate(action) if direction < 0 else action, state))
    costs = []
    for gate in GATES:
        overlaps = [
            Fraction(dot(state, gate.apply(state)), register.norm(state))
            for state in inputs + outgoing
        ]
        if all(0 < overlap < 1 for overlap in overlaps):
            minus_in, plus_in, minus_out, plus_out = overlaps
            costs.append((gate.address, minus_in * minus_out / (plus_in * plus_out)))
    return costs, outgoing


def can_mount(costs, target):
    identity = ONE, ONE
    pending = deque([identity])
    seen = {identity}
    while pending:
        action = pending.popleft()
        if mount(action) == target:
            return True
        for address, _ in costs:
            successor = compose(action, KEYS[address])
            if successor not in seen:
                seen.add(successor)
                pending.append(successor)
    return False


def verify_reversed_inverse_words():
    cases = []
    for middle, functionals in FUNCTIONALS:
        minus_i = scale(I, -1)
        even_first = even_direction(minus_i, middle)
        even_second = even_direction(middle, I)
        stages = (
            (even_first, minus_i, -1),
            (even_first, middle, 1),
            (even_second, middle, -1),
            (even_second, I, 1),
        )
        states = [register.endpoint.INITIAL] * 2
        tables = []
        for even, odd, direction in stages:
            prices, states = one_stage(states, even, odd, direction)
            tables.append(prices)
        for state, sign in zip(states, (-1, 1)):
            assert state == scale(multiply(I, register.endpoint.INITIAL), 36 * sign)

        filters = []
        for functional in functionals:
            retained = []
            for prices in tables:
                exact = [
                    (address, ratio,
                     sum(weight * register.valuation(ratio, prime)
                         for prime, weight in functional.items()))
                    for address, ratio in prices
                ]
                assert all(weight >= 0 for _, _, weight in exact)
                retained.append([(address, ratio) for address, ratio, weight in exact
                                 if weight == 0])
            tables = retained
            availability = [can_mount(prices, (even, odd))
                            for prices, (even, odd, _) in zip(tables, stages)]
            filters.append({"linear_combination": functional,
                            "zero_cost_gate_counts": list(map(len, tables)),
                            "mount_available": availability})
        assert not all(filters[-1]["mount_available"])
        cases.append({"middle_axis": middle, "filters": filters})
    return cases


def follow(word, state):
    overlaps = []
    for gate in word:
        image = gate.apply(state)
        assert image is not None
        overlap = Fraction(dot(state, image), register.norm(state))
        assert 0 < overlap < 1
        overlaps.append(overlap)
        state = image
    return state, overlaps


def equal_clock_witness(shared_calibration=False):
    # Each pair is the entrance word and a second word with the same
    # full action. The second word is inverted for the actual exit.
    addressed_frames = (
        ((7, 455), (770, 14)),
        ((6,), (286, 10, 195)),
        ((10010, 2145, 2310), (1,)),
        ((1, 30030), (13, 2310)),
    )
    negative_corrections = ((42, 286), (15015, 5), (10010, 30), (15015, 5))
    positive_padding = (7, 143, 1001, 1)
    first_even = even_direction(scale(I, -1), J)
    second_even = even_direction(J, I)
    stages = (
        (first_even, scale(I, -1), -1),
        (first_even, J, 1),
        (second_even, J, -1),
        (second_even, I, 1),
    )
    states = [register.endpoint.INITIAL] * 2
    stage_ratios = []
    signed_overlaps = []
    products = [Fraction(1), Fraction(1)]
    certificate = []
    for (entrance_ids, drawing_ids), (even, odd, direction) in zip(addressed_frames, stages):
        entrance = tuple(GATES_BY_ADDRESS[address] for address in entrance_ids)
        drawing = tuple(GATES_BY_ADDRESS[address] for address in drawing_ids)
        exit_word = tuple(gate.inverse() for gate in reversed(drawing))
        assert register.word_key(entrance) == register.word_key(drawing)
        assert mount(register.word_key(entrance)) == (even, odd)

        amounts = []
        for index, mark in enumerate((-1, 1)):
            before = states[index]
            entered, first_overlaps = follow(entrance, before)
            canonical = multiply((1, 1 if shared_calibration else mark, 0, 0), DIAGONAL)
            operation = conjugate(canonical) if direction < 0 else canonical
            extra_overlaps = []
            if shared_calibration and mark < 0:
                correction = tuple(GATES_BY_ADDRESS[address]
                                   for address in negative_corrections[len(stage_ratios)])
                expected_correction = (I, ONE if direction < 0 else scale(ONE, -1))
                assert register.word_key(correction) == expected_correction
                if direction < 0:
                    adjusted, extra_overlaps = follow(correction, entered)
                    called = multiply(operation, adjusted)
                else:
                    called, extra_overlaps = follow(correction, multiply(operation, entered))
            elif shared_calibration:
                outward = GATES_BY_ADDRESS[positive_padding[len(stage_ratios)]]
                restored, extra_overlaps = follow((outward, outward.inverse()), entered)
                assert restored == entered
                called = multiply(operation, restored)
            else:
                called = multiply(operation, entered)
            if shared_calibration:
                assert len(extra_overlaps) == 2 and prod(extra_overlaps) == Fraction(1, 4)
            output, last_overlaps = follow(exit_word, called)
            mounted = multiply((1, *scale(odd[1:], mark)), even)
            assert output == multiply(conjugate(mounted) if direction < 0 else mounted, before)
            states[index] = output
            overlap_product = prod(first_overlaps + extra_overlaps + last_overlaps)
            amounts.append(overlap_product)
            products[index] *= overlap_product
        stage_ratios.append(amounts[0] / amounts[1])
        signed_overlaps.append(Fraction(dot(*states), register.norm(states[0])))
        if len(stage_ratios) == 3:
            assert products[0] == products[1]
            body = tuple(Fraction(value, 49) for value in (0, -15, 24, 40))
            expected = (0, Fraction(2, 3), Fraction(-1, 3), Fraction(2, 3))
            assert register.norm(body) == 1
            for state, sense in zip(states, (1, -1)):
                rotated = multiply(multiply(state, body), conjugate(state))
                assert scale(rotated, Fraction(1, register.norm(state))) == scale(expected, sense)
        row = {"entrance": entrance_ids, "exit": [gate.address for gate in exit_word],
               "mount": [even, odd], "direction": direction,
               "overlap_products": list(map(str, amounts))}
        if shared_calibration:
            outward = positive_padding[len(stage_ratios) - 1]
            row["negative_correction"] = negative_corrections[len(stage_ratios) - 1]
            row["positive_padding"] = (outward, 30030 // outward)
        certificate.append(row)
    assert stage_ratios == [Fraction(5, 147), Fraction(1), Fraction(147, 5), Fraction(1)]
    assert signed_overlaps == [0, 0, 0, -1]
    assert products[0] == products[1]
    for state, sign in zip(states, (-1, 1)):
        assert state == scale(multiply(I, register.endpoint.INITIAL), 36 * sign)
    return {"stages": certificate, "common_fixed_overlap_product": str(products[0]),
            "intervening_signed_overlaps": list(map(str, signed_overlaps)),
            "third_stage_opposite_spatial_readings_at_equal_clocks": True,
            "integer_endpoints": states}


if __name__ == "__main__":
    print(json.dumps({
        "reversed_inverse_word_obstructions": verify_reversed_inverse_words(),
        "equal_clock_witness": equal_clock_witness(),
        "one_calibration_equal_clock_witness": equal_clock_witness(shared_calibration=True),
    }, indent=2))
