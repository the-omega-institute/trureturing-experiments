"""Exact integer execution of the recurrent full-clock address controller."""

from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


full_clock = run_path(str(Path(__file__).with_name("orthogonal-native-full-clock-replay.py")))
native = full_clock["source"]["native"]
history = native["history"]
matrices = native["twice_gate"]
primes = (17, 19)
phase_count = 6
arm_count = 2
address_count = 64
stages = tuple(product(range(arm_count), range(address_count), range(phase_count)))


class Rule(NamedTuple):
    stage: tuple
    input_tag: int
    output_tag: int
    letter: int


def index(arm, address, phase):
    return 1 + address + 64 * arm + 128 * (phase // 2)


def tag(arm, address, phase):
    return primes[phase % 2] ** index(arm, address, phase)


def literal(arm, address, phase):
    if arm == 1 and phase < 3:
        return address
    return address ^ 63


def build_controller():
    ordered = sorted(stages, key=lambda stage: (stage[2] % 2, -index(*stage)))
    return tuple(Rule(
        (arm, address, phase),
        tag(arm, address, phase),
        tag(arm, address, (phase + 1) % phase_count),
        literal(arm, address, phase),
    ) for arm, address, phase in ordered)


def first_step(rules, state):
    for rule in rules:
        # Coprime tags and invertibility modulo their primes make this
        # a necessary factor of the four-coordinate integer quotient.
        if any(value % rule.input_tag for value in state):
            continue
        data = tuple(value // rule.input_tag for value in state)
        numerator = tuple(full_clock["dot"](row, data) for row in matrices[rule.letter])
        if all(value % 2 == 0 for value in numerator):
            return rule, tuple(rule.output_tag * (value // 2) for value in numerator)
    return None


def first_scalar_step(rules, code):
    for rule in rules:
        quotient, remainder = divmod(code, rule.input_tag)
        if remainder == 0:
            return rule, rule.output_tag * quotient
    return None


def check_native_matrices():
    basis = native["basis"]
    for address in range(address_count):
        matrix = matrices[address]
        inverse = matrices[address ^ 63]
        for column, row in product(range(4), repeat=2):
            assert sum(matrix[row][k] * matrix[k][column] for k in range(4)) == (
                2 * inverse[row][column]
            )
            assert sum(inverse[row][k] * matrix[k][column] for k in range(4)) == (
                4 if row == column else 0
            )
        for axis in basis:
            components = history["action"](*full_clock["catalogue"][address], axis)
            assert all((2 * value).denominator == 1 for value in components)


def check_returns():
    rules = build_controller()
    assert len(rules) == len({rule.input_tag for rule in rules}) == 768
    accepted_total = 0
    for row_index, (x, _) in enumerate(full_clock["EIGHT_ROWS"]):
        scaled = tuple(2 * value for value in x)
        assert first_step(rules, scaled) is None
        mounting_code = 23 ** row_index
        assert first_scalar_step(rules, mounting_code) is None
        cells = full_clock["cell_table"](x)
        accepted = {address for addresses in cells.values() for address in addresses}
        assert len(accepted) == 12
        paths = set()
        for arm, address in product(range(arm_count), accepted):
            initial = tuple(tag(arm, address, 0) * value for value in scaled)
            loaded = primes[0] ** (1 + 64 * arm)
            for bit in range(6):
                loaded *= primes[0] ** ((address >> bit & 1) * 2 ** bit)
            assert loaded == tag(arm, address, 0)
            assert loaded // primes[0] ** (64 * arm) == tag(0, address, 0)
            state = initial
            code = loaded * mounting_code
            left_total = right_total = history["one"]
            current_data = scaled
            path = []
            for phase in range(phase_count):
                rule, output = first_step(rules, state)
                scalar_rule, code = first_scalar_step(rules, code)
                assert scalar_rule == rule and rule.stage == (arm, address, phase)
                assert code == rule.output_tag * mounting_code
                output_data = tuple(value // rule.output_tag for value in output)
                raw_numerator = tuple(
                    rule.output_tag * full_clock["dot"](row, state)
                    for row in matrices[rule.letter]
                )
                assert raw_numerator == tuple(2 * rule.input_tag * value for value in output)
                assert gcd(*output_data, primes[0] * primes[1]) == 1
                assert 2 * full_clock["dot"](current_data, output_data) == (
                    full_clock["dot"](scaled, scaled)
                )
                left, right = full_clock["catalogue"][rule.letter]
                left_total = history["multiply"](left, left_total)
                right_total = history["multiply"](right, right_total)
                path.append(output_data)
                state = output
                current_data = output_data
            assert state == initial
            assert code == loaded * mounting_code
            assert left_total == right_total == history["one"]
            assert tuple(path) not in paths
            paths.add(tuple(path))
        assert len(paths) == 24
        accepted_total += len(accepted)
    witness = (4, -4, -4, -1)
    assert tuple(full_clock["dot"](row, witness) for row in matrices[2]) == (11, -5, 5, -5)
    assert accepted_total == 96
    print("PASS. Scalar and vector rules return exactly in both arms at all 96 admitted row/address pairs.")
    print("PASS. The 24 paths at each fixed mounting are distinct, and scale two is sharp.")


if __name__ == "__main__":
    check_native_matrices()
    full_clock["check_eight_rows"]()
    check_returns()
