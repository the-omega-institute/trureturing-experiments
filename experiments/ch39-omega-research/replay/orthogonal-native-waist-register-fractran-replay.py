"""Execute the 167 scalar FRACTRAN instructions for every address and arm."""

from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


actuator = run_path(str(Path(__file__).with_name("orthogonal-native-compiled-waist-actuator-replay.py")))
# Literal addresses assign p=2 to the most significant bit.
address_a = (13, 11, 7, 5, 3, 2)
address_b = (17, 19, 23, 29, 31, 37)
arm_a, arm_b = (41, 43)
phase_primes = (47, 53)
preparation_slots = 7
return_slots = 78


class Slot(NamedTuple):
    zero_label: tuple
    one_label: tuple = ()
    read_prime: int = 1
    write_prime: int = 1


class Rule(NamedTuple):
    numerator: int
    denominator: int
    label: tuple


def phase_tag(index):
    return phase_primes[index % 2] ** (1 + index // 2)


def register_slots(inverse):
    order = reversed(range(6)) if inverse else range(6)
    source, target = (address_b, address_a) if inverse else (address_a, address_b)
    sign = -1 if inverse else 1
    return [Slot(("R", -sign * 2**bit), ("R", sign * 2**bit),
                 source[bit], target[bit]) for bit in order]


def compile_rules():
    slots = [Slot(("P", 0)), *register_slots(False)]
    for pulse in range(6):
        slots.extend(register_slots(True))
        if pulse < 4:
            read, write = (arm_a, arm_b) if pulse % 2 == 0 else (arm_b, arm_a)
            slots.append(Slot(("G", -1), ("G", 1 if pulse < 3 else -1), read, write))
        else:
            slots.append(Slot(("G", -1)))
        slots.extend(register_slots(False))
    assert len(slots) == preparation_slots + return_slots == 85
    assert max(index // 2 + 1 for index in range(len(slots))) == 43
    rules = []
    for parity in (0, 1):
        for phase in reversed(range(parity, len(slots), 2)):
            slot = slots[phase]
            next_phase = preparation_slots if phase + 1 == len(slots) else phase + 1
            source, target = phase_tag(phase), phase_tag(next_phase)
            if slot.one_label:
                rules.append(Rule(target * slot.write_prime, source * slot.read_prime,
                                  slot.one_label))
            rules.append(Rule(target, source, slot.zero_label))
    assert len(rules) == 167
    return tuple(rules)


def play(rules, state, count):
    labels = []
    for _ in range(count):
        for numerator, denominator, label in rules:
            quotient, remainder = divmod(state, denominator)
            if remainder == 0:
                state = quotient * numerator
                labels.append(label)
                break
        else:
            raise AssertionError("The scalar program halted early")
    return state, tuple(labels)


def encode(address, arm, bank):
    address_state = prod(prime for bit, prime in enumerate(bank) if address >> bit & 1)
    return address_state * arm_a**arm


def main():
    rules = compile_rules()
    for address, arm in product(range(64), (0, 1)):
        initial = phase_tag(0) * encode(address, arm, address_a)
        entry, prelude = play(rules, initial, preparation_slots)
        expected_preparation = (("P", 0),) + tuple(
            ("R", step) for step in actuator["registry_steps"](address, False)
        )
        assert prelude == expected_preparation
        assert entry == phase_tag(preparation_slots) * encode(address, arm, address_b)
        state, labels = play(rules, entry, return_slots)
        expected_return = tuple((gate, step) for gate, _, _, step in
                                actuator["arc_word"](address, 1, bool(arm), False))
        assert labels == expected_return
        assert state == entry
    print("PASS. 167 scalar fractions emit the exact preparation and repeating arc labels for all 128 address/arm inputs.")


if __name__ == "__main__":
    main()
