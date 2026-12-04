"""Replay the twelve fixed gates and four marked integer calls under prime guards."""

from dataclasses import dataclass
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path
import importlib.util
import json

source = Path(__file__).with_name("zero-pis-native-quadratic-endpoint.py")
spec = importlib.util.spec_from_file_location("endpoint", source)
endpoint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(endpoint)
multiply = endpoint.multiply
conjugate = endpoint.conjugate
dot = endpoint.dot
ONE = (1, 0, 0, 0)

D4_BASIS = (
    (1, -1, 0, 0),
    (0, 1, -1, 0),
    (0, 0, 1, -1),
    (0, 0, 1, 1),
)


def norm(state):
    return dot(state, state)


def scaled(state, factor):
    return tuple(factor * value for value in state)


def integral_quotient(state, denominator):
    if any(value % denominator for value in state):
        return None
    return tuple(value // denominator for value in state)


@dataclass(frozen=True)
class Gate:
    left: tuple
    right: tuple
    denominator: int
    address: int | None = None

    def numerator(self, state):
        return multiply(multiply(self.left, state), conjugate(self.right))

    def apply(self, state):
        return integral_quotient(self.numerator(state), self.denominator)

    def inverse(self):
        return Gate(conjugate(self.left), conjugate(self.right), self.denominator,
                    30030 // self.address)


def fixed(left_signs, right_signs):
    return Gate((1, *left_signs), (1, *right_signs), 4,
                endpoint.gate_address(left_signs, right_signs))


def prime_tags():
    tags = []
    value = 17
    while len(tags) < 34:
        if all(value % candidate for candidate in range(2, isqrt(value) + 1)):
            tags.append(value)
        value += 1
    return tags


def program(mark):
    action = (-mark, 1, 1 - mark, 1 + mark)
    assert norm(action) == 6
    instructions = []
    for _, _, direction, word in endpoint.STAGES:
        gates = tuple(fixed(*signs) for signs in word)
        call = conjugate(action) if direction < 0 else action
        instructions.extend((*gates, Gate(call, ONE, 1), *(g.inverse() for g in reversed(gates))))
    return instructions


def acute_sign_corrections(all_gates):
    positive = (-1, 1, 0, 2)
    negative = (1, 1, 2, 0)
    assert multiply((0, -1, 0, 0), positive) == negative
    placement_states = []
    state = endpoint.INITIAL
    for _, _, direction, word in endpoint.STAGES:
        gates = tuple(fixed(*signs) for signs in word)
        for gate in gates:
            state = gate.apply(state)
        if direction == 1:
            placement_states.append((False, multiply(positive, state)))
            state = multiply(negative, state)
        else:
            placement_states.append((True, state))
            state = multiply(conjugate(negative), state)
        for gate in reversed(gates):
            state = gate.inverse().apply(state)

    survivors = {}
    placement_products = [set() for _ in placement_states]
    for first, second in product(all_gates, repeat=2):
        if (multiply(second.left, first.left) != (0, -4, 0, 0)
                or multiply(second.right, first.right) != (4, 0, 0, 0)):
            continue
        overlaps = []
        for index, (inverse, start) in enumerate(placement_states):
            a, b = (second.inverse(), first.inverse()) if inverse else (first, second)
            middle = a.apply(start)
            finish = b.apply(middle)
            assert finish == multiply((0, 1 if inverse else -1, 0, 0), start)
            before = Fraction(dot(start, middle), norm(start))
            after = Fraction(dot(middle, finish), norm(middle))
            overlaps.extend((before, after))
            if 0 < before < 1 and 0 < after < 1:
                placement_products[index].add(before * after)
        if all(0 < overlap < 1 for overlap in overlaps):
            survivors[(first.address, second.address)] = prod(overlaps)
    assert survivors == {
        (195, 385): Fraction(79, 32 * 98**3),
        (11, 273): Fraction(79**3, 8 * 98**5),
    }
    costs = {Fraction(1, 196), Fraction(79, 9604), Fraction(1, 4),
             Fraction(960, 2401), Fraction(79, 196)}
    assert all(options == costs for options in placement_products)
    assert all(cost.numerator % 191 and cost.denominator % 191 for cost in costs)
    return {
        "common_words": [
            {"addresses": addresses, "overlap_product": str(overlap)}
            for addresses, overlap in sorted(survivors.items())
        ],
        "overlap_products_at_each_placement": [str(cost) for cost in sorted(costs)],
    }


def extend_word_key(action, gate):
    left, right = action
    left = scaled(multiply(gate.left, left), Fraction(1, 2))
    right = scaled(multiply(gate.right, right), Fraction(1, 2))
    sign = 1 if next(value for value in left if value) > 0 else -1
    return scaled(left, sign), scaled(right, sign)


def word_key(word):
    action = ONE, ONE
    for gate in word:
        action = extend_word_key(action, gate)
    return action


def valuation(value, prime):
    numerator, denominator = value.numerator, value.denominator
    result = 0
    while numerator % prime == 0:
        numerator //= prime
        result += 1
    while denominator % prime == 0:
        denominator //= prime
        result -= 1
    return result


def forced_frame_valuation(all_gates, traces):
    quaternion_units = [
        tuple(sign if index == coordinate else 0 for index in range(4))
        for sign, coordinate in product((-1, 1), range(4))
    ]
    hurwitz_generator = (Fraction(1, 2),) * 4
    representatives = ONE, hurwitz_generator, multiply(hurwitz_generator, hurwitz_generator)
    character = {multiply(representative, unit): residue
                 for residue, representative in enumerate(representatives)
                 for unit in quaternion_units}
    assert len(character) == 24
    for left, right in product(character, repeat=2):
        assert character[multiply(left, right)] == (character[left] + character[right]) % 3

    # Two prescribed block actions have unequal left and right coset residues.
    # An acute edge of valuation zero can carry only equal residues.
    first = tuple(fixed(*signs) for signs in endpoint.STAGES[0][3])
    second = tuple(fixed(*signs) for signs in endpoint.STAGES[1][3])
    required = ((3, tuple(gate.inverse() for gate in reversed(first))), (5, second))
    certificate = []
    for stage_index, target_word in required:
        start = traces[-1][stage_index]
        positive_start = traces[1][stage_index]
        target_characters = tuple(character[part] for part in word_key(target_word))
        assert target_characters[0] != target_characters[1]
        projective_stabilizer = []
        for left, right in product(character, repeat=2):
            output = multiply(multiply(left, positive_start), conjugate(right))
            if output in (positive_start, scaled(positive_start, -1)):
                projective_stabilizer.append((left, right))
        assert set(projective_stabilizer) == set(product((ONE, scaled(ONE, -1)), repeat=2))
        counts = Counter()
        for gate in all_gates:
            overlap = Fraction(dot(start, gate.apply(start)), norm(start))
            if 0 < overlap < 1:
                left, right = (character[part] for part in word_key((gate,)))
                exponent = valuation(overlap, 13)
                assert exponent == (left != right)
                counts[exponent] += 1
        assert counts == {0: 24, 1: 12}
        certificate.append({"starts_after_instruction": stage_index,
                            "required_action_characters": target_characters,
                            "positive_projective_stabilizer_pairs": len(projective_stabilizer),
                            "acute_gates_by_13_adic_valuation": dict(counts)})
    return certificate


def replay():
    trigrams = tuple(product((-1, 1), repeat=3))
    all_gates = [fixed(*signs) for signs in product(trigrams, repeat=2)]
    for gate in all_gates:
        for basis in D4_BASIS:
            image = gate.apply(basis)
            assert image is not None and sum(image) % 2 == 0
    tags = prime_tags()
    rules = []
    for offset, mark in ((0, -1), (17, 1)):
        code = program(mark)
        assert len(code) == 16
        for step, gate in enumerate(code):
            rules.append((tags[offset + step], tags[offset + step + 1], gate))

    traces = {}
    baseline_products = {}
    for offset, mark in ((0, -1), (17, 1)):
        state = endpoint.INITIAL
        encoded = scaled(state, tags[offset])
        calls = 0
        overlaps = []
        traces[mark] = [state]
        for index in range(16):
            enabled = []
            for number, (guard, next_tag, instruction) in enumerate(rules):
                candidate = integral_quotient(
                    scaled(instruction.numerator(encoded), next_tag),
                    guard * instruction.denominator,
                )
                if candidate is not None:
                    enabled.append((number, next_tag, instruction, candidate))
            assert len(enabled) == 1
            number, next_tag, instruction, candidate = enabled[0]
            assert number == (0 if mark < 0 else 16) + index
            new_state = integral_quotient(candidate, next_tag)
            assert new_state is not None and new_state == instruction.apply(state)
            if instruction.address is None:
                calls += 1
            else:
                overlaps.append(Fraction(dot(state, new_state), norm(state)))
            assert sum(new_state) % 2 == 0 and norm(new_state) == 196 * 6**calls
            state, encoded = new_state, candidate
            traces[mark].append(state)
        assert min(overlaps) == Fraction(1, 98) and max(overlaps) == Fraction(40, 49)
        baseline_products[mark] = prod(overlaps)
        assert calls == 4 and state == scaled((108, -468, 108, -108), mark)
        assert all(integral_quotient(scaled(instruction.numerator(encoded), next_tag),
                                     guard * instruction.denominator) is None
                   for guard, next_tag, instruction in rules)

    # The same rational body vector gives opposite spatial readouts after
    # the second relative call and the restoration of its fixed frame.
    body = tuple(Fraction(value, 49) for value in (0, -40, 15, -24))
    assert norm(body) == 1
    for mark, trace in traces.items():
        state = trace[8]
        rotated = scaled(multiply(multiply(state, body), conjugate(state)), Fraction(1, norm(state)))
        assert rotated == (0, 0, 0, -mark)

    baseline_ratio = baseline_products[-1] / baseline_products[1]
    assert baseline_ratio == Fraction(838963489, 33300)
    assert baseline_ratio.numerator % 191 == 0 and baseline_ratio.numerator % 191**2 != 0
    assert baseline_ratio.denominator % 191 != 0
    for state in traces[1]:
        for gate in all_gates:
            image = gate.apply(state)
            overlap = Fraction(dot(state, image), norm(state))
            if 0 < overlap < 1:
                assert overlap.numerator % 191 and overlap.denominator % 191
                assert overlap.numerator % 13 and overlap.denominator % 13

    return {
        "rule_count": len(rules),
        "rules": [
            {"guard": guard, "output_tag": next_tag, "left": gate.left,
             "right": gate.right, "divisor": gate.denominator, "address": gate.address}
            for guard, next_tag, gate in rules
        ],
        "untagged_traces": traces,
        "second_stage_k_reading": {-1: 1, 1: -1},
        "original_negative_to_positive_fixed_overlap_product_ratio": str(baseline_ratio),
        "positive_branch_native_orbit_overlaps_are_191_adic_units": True,
        "frame_valuation_obstruction_at_every_word_length": forced_frame_valuation(all_gates, traces),
        "shared_positive_call_sign_corrections": acute_sign_corrections(all_gates),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
