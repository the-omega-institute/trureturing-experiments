#!/usr/bin/env python3
"""Replay two mixed-tag cycles of the pinned 128 chiral actions."""

from pathlib import Path
from runpy import run_path

baseline = run_path(str(Path(__file__).with_name("native-64-state-parity-guard.py")))


def replay(first_prime, second_prime, bridges, groups, expected_loads, expected_height):
    powers = [(0, 0), *bridges]
    loads = {1: 0, 2: 0, 3: 0}
    offset = 0
    for block in range(1, 54):
        group = groups[block - 1] if block <= len(groups) else 0
        offset += group
        powers.append((block + offset, 0))
        if group:
            loads[group] += block + 1
            powers.append((group, loads[group]))
        powers.append((0, block))
    powers.append((54 + offset, 0))

    assert len(powers) == len(set(powers)) == 128
    assert powers[0] == (0, 0) and loads == expected_loads
    guards = [
        (max(0, a - next_a), max(0, b - next_b))
        for (a, b), (next_a, next_b) in zip(powers, powers[1:] + powers[:1])
    ]
    for stage, guard in enumerate(guards[1:len(bridges) + 1], 1):
        assert guard[0] > max(groups) and guard[1] > 0
        next_power = powers[stage + 1]
        assert any(threshold > exponent for threshold, exponent in zip(guard, next_power))

    def ordinary_priority(stage):
        first, second = guards[stage]
        return first > 0 and second > 0, first, second

    priority = list(range(1, len(bridges) + 1))
    ordinary_stages = range(len(bridges) + 1, len(powers))
    priority.extend(sorted(ordinary_stages, key=ordinary_priority, reverse=True))
    priority.append(0)

    for stage, power in enumerate(powers):
        first_enabled = next(
            candidate for candidate in priority
            if all(exponent >= threshold for exponent, threshold in zip(power, guards[candidate]))
        )
        assert first_enabled == stage

    tags = [first_prime**a * second_prime**b for a, b in powers]
    height = baseline["verify_tagged_scan"](tags, priority, require_unique=False)
    assert height == expected_height
    print(f"Controls {first_prime}, {second_prime}: exact signed period 128.")
    print(f"Maximum absolute coordinate: {height} ({height.bit_length()} magnitude bits).")
    return tuple(powers)


WITNESS_3_5 = replay(
    3, 5,
    ((39, 15), (35, 7), (31, 3), (15, 2), (7, 1)),
    (2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3),
    {1: 52, 2: 52, 3: 31},
    27 * 5**52,
)
replay(
    2, 3,
    ((46, 7), (39, 3), (19, 2), (9, 1)),
    (1, 1, 2, 1, 2, 2, 2, 1, 3, 2, 3, 3, 3, 2, 1, 1),
    {1: 52, 2: 51, 3: 49},
    3**54,
)


def least_initial_chain_tag(largest_group, length):
    # Work backwards from the last mixed tag, whose destination is pure 3.
    possible = {(largest_group + 2, 1)}
    for _ in range(length - 1):
        predecessors = set()
        for three, five in possible:
            predecessors.add((max(2 * three + 1, three + largest_group + 1), five + 1))
            predecessors.add((three + largest_group + 1, 2 * five + 1))
        possible = predecessors
    return min(3**three * 5**five for three, five in possible)


limit = 2**125 - 1
assert 3 * 5**53 <= limit < 3 * 5**54
assert 3**78 <= limit < 3**79
assert 3**2 * 5**52 <= limit < 3**2 * 5**53
assert 3**3 * 5**51 <= limit < 3**3 * 5**52
for largest_group, chain_length in ((1, 12), (2, 8), (3, 6)):
    assert 3 * least_initial_chain_tag(largest_group, chain_length) > limit

assert sum(range(2, 11)) == 54 > 52
assert sum(range(2, 15)) == 104 > 52 + 51
assert sum(range(2, 17)) == 135 > 52 + 51 + 16 + 15
print("The descending initial-chain family with controls 3 and 5 requires 126 bits.")


def bridge_fits(largest_group, length, first_pure_exponent, magnitude_limit):
    possible = {(largest_group + 1 + first_pure_exponent, 1)}
    for _ in range(length - 1):
        successors = set()
        for a, b in possible:
            successors.add((max(2 * a + 1, a + largest_group + 1), b + 1))
            successors.add((a + largest_group + 1, 2 * b + 1))
        possible = {
            (a, b) for a, b in successors if 3 * 2**a * 3**b <= magnitude_limit
        }
    return any(3 * 2**a * 3**b <= magnitude_limit for a, b in possible)


def admits_group_loads(weights, cost_limit, capacities):
    from functools import cache

    @cache
    def pack(remaining, budget, loads):
        if not remaining:
            return True
        last_available_group = min(len(loads), budget - len(remaining) + 1)
        if last_available_group <= 0 or sum(loads[:last_available_group]) < sum(remaining):
            return False
        weight = remaining[-1]
        for index, capacity in enumerate(loads[:last_available_group]):
            if capacity >= weight:
                reduced = loads[:index] + (capacity - weight,) + loads[index + 1:]
                if pack(remaining[:-1], budget - index - 1, reduced):
                    return True
        return False

    return pack(tuple(weights), cost_limit, tuple(capacities))


limit_85 = 2**85 - 1
assert 3**53 <= limit_85 < 3**54
assert 3 * 2**83 <= limit_85 < 3 * 2**84
assert not bridge_fits(1, 7, 1, limit_85)
assert not bridge_fits(3, 6, 2, limit_85)
assert not bridge_fits(4, 6, 1, limit_85)
capacities_85 = [
    max(power for power in range(54) if 3 * 2**group * 3**power <= limit_85)
    for group in range(1, 15)
]
assert capacities_85[:3] == [51, 51, 50]
assert sum(range(2, 18)) == sum(capacities_85[:3]) == 152
assert not admits_group_loads(range(2, 19), 30, capacities_85)
print("The descending initial-chain family with controls 2 and 3 requires 86 bits.")


def excludes_by_valuation_budget(bits):
    from itertools import accumulate
    from math import gcd

    scalar_limit = (2**bits - 1) // 3
    power_two = [2**a for a in range(bits) if 2**a <= scalar_limit]
    power_three = [3**b for b in range(bits) if 3**b <= scalar_limit]
    cells = [
        (a, b)
        for a, first in enumerate(power_two)
        for b, second in enumerate(power_three)
        if first * second <= scalar_limit
    ]
    mixed = [(a, b) for a, b in cells if a > 0 and b > 0]
    max_first = len(power_two) - 1
    max_second = len(power_three) - 1

    def axis_budgets(pairs, max_rise, max_drop):
        axis = [0, *accumulate(range(max_rise, -1, -1))]
        off_axis = [0, *accumulate(sorted((a for a, b in pairs if b > 0), reverse=True))]
        budgets = {}
        for rises in range(max_drop + 1):
            for drops in range(max_rise + 1):
                # Telescoping pure guard gaps limits the total second
                # destination coordinate to max_drop - rises.
                least_on_axis = max(0, 2 * rises - max_drop, rises - len(off_axis) + 1)
                most_on_axis = min(rises, max_rise + 1, drops + 1)
                drop_cost = drops * (drops + 1) // 2
                options = []
                for on_axis in range(least_on_axis, most_on_axis + 1):
                    axis_net = axis[on_axis] - drop_cost
                    if on_axis:
                        # Cancel the guard drop at each positive axis destination.
                        uncancelled = max(0, drops - on_axis)
                        cancelled_bound = max_rise - drops - uncancelled * (uncancelled + 1) // 2
                        axis_net = min(axis_net, cancelled_bound)
                    options.append(axis_net + off_axis[rises - on_axis])
                if options:
                    budgets[rises, drops] = max(options)
        return budgets

    first_budgets = axis_budgets(cells, max_first, max_second)
    second_budgets = axis_budgets([(b, a) for a, b in cells], max_second, max_first)
    weighted_costs = []
    for u in range(17):
        for v in range(17):
            if gcd(u, v) == 1:
                mixed_cost = sorted(u * a + v * b for a, b in mixed)
                zero_rise = max(u * a + v * b for a, b in cells)
                weighted_costs.append((u, v, [0, *accumulate(mixed_cost)], zero_rise))

    for horizontal in range(len(power_two)):
        for vertical in range(len(power_three)):
            count = 127 - horizontal - vertical
            first_budget = first_budgets.get((vertical, horizontal))
            second_budget = second_budgets.get((horizontal, vertical))
            if not 0 <= count <= len(mixed) or first_budget is None or second_budget is None:
                continue
            if all(prefix[count] <= u * first_budget + v * second_budget + zero_rise
                   for u, v, prefix, zero_rise in weighted_costs):
                return False
    return True


assert excludes_by_valuation_budget(48)
print("Any two-prime mixed-tag cycle of this fixed word requires at least 49 bits.")
