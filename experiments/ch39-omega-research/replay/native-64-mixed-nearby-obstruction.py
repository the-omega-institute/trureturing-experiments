"""Exclude 125-bit mixed tags within ten edits of the pinned witness."""

from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
LIMIT = 2**125 - 1
RADIUS = 10


def payload_maxima(baseline):
    rotor_actions = []
    for address in baseline["ORDERED_ADDRESSES"]:
        left = baseline["letters"][address // 8]
        right = baseline["conjugate"](baseline["letters"][address % 8])
        rotor_actions.extend(((left, True), (right, False)))

    def apply(rotor, left, payload):
        mul = baseline["hamilton"]
        numerator = mul(rotor, payload) if left else mul(payload, rotor)
        assert all(value % 2 == 0 for value in numerator)
        return tuple(value // 2 for value in numerator)

    seed = (0, 1, 1, 4)
    payload, maxima = seed, []
    for rotor, left in rotor_actions:
        maxima.append(max(map(abs, payload)))
        for raw_rotor, raw_left in rotor_actions:
            image = apply(raw_rotor, raw_left, payload)
            assert all(any(value % prime for value in image) for prime in (3, 5))
        payload = apply(rotor, left, payload)
    assert payload == seed
    return maxima


def guard(tag, successor):
    a, b = tag
    next_a, next_b = successor
    return max(0, a - next_a), max(0, b - next_b)


def certify(original, maxima):
    stages = tuple(range(len(original)))
    successor = stages[1:] + stages[:1]
    predecessor = stages[-1:] + stages[:-1]
    assert len(stages) == 128 and original[0] == (0, 0)
    overflow = tuple(i for i in (127, 43)
                     if maxima[i] * 3**original[i][0] * 5**original[i][1] > LIMIT)
    assert len(overflow) == sum(m * 3**a * 5**b > LIMIT
                               for m, (a, b) in zip(maxima, original, strict=True)) == 2

    # Test the two small supports from the independent audit first.
    first = (123, 125, 127)
    second = (25, 26, 31, 32, 36, 37, 38, 39, 40, 41, 42, 43, 44, 124)
    ordered_pairs = tuple(dict.fromkeys((*combinations(first, 2), *combinations(second, 2),
                                         *combinations(stages, 2))))
    values = list(original)
    guards = [guard(values[i], values[successor[i]]) for i in stages]

    def place(stage, tag):
        values[stage] = tag
        before = predecessor[stage]
        guards[before] = guard(values[before], tag)
        guards[stage] = guard(tag, values[successor[stage]])

    @cache
    def alternatives(stage, budget):
        a, b = original[stage]
        result = []
        for delta_a in range(-min(a, budget), budget + 1):
            remaining = budget - abs(delta_a)
            for delta_b in range(-min(b, remaining), remaining + 1):
                cost = abs(delta_a) + abs(delta_b)
                candidate = a + delta_a, b + delta_b
                if cost and maxima[stage] * 3**candidate[0] * 5**candidate[1] <= LIMIT:
                    result.append((cost, candidate))
        return sorted(result)

    def required_edit():
        for stage in overflow:
            if values[stage] == original[stage]:
                return (stage,)
        seen = {}
        for stage, tag in enumerate(values):
            if tag in seen:
                return stage, seen[tag]
            seen[tag] = stage

        for i, j in ordered_pairs:
            a, b = values[i]
            c, d = values[j]
            gi, hi = guards[i]
            gj, hj = guards[j]
            if a >= gj and b >= hj and c >= gi and d >= hi:
                return tuple(dict.fromkeys((i, successor[i], j, successor[j])))

        return None

    visited = set()

    def exclude(budget, edits):
        state = tuple(sorted(edits))
        if state in visited:
            return
        visited.add(state)
        required = required_edit()
        assert required is not None, state
        if not budget:
            return
        for stage in required:
            if stage == 0 or values[stage] != original[stage]:
                continue
            for cost, candidate in alternatives(stage, budget):
                place(stage, candidate)
                exclude(budget - cost, (*edits, (stage, candidate)))
                place(stage, original[stage])

    exclude(RADIUS, ())
    print(f"Excluded every 125-bit realization within distance {RADIUS}.")
    print(f"Visited {len(visited)} distinct partial assignments.")


if __name__ == "__main__":
    model = run_path(str(ROOT / "native-64-mixed-chain.py"))
    certify(model["WITNESS_3_5"], payload_maxima(model["baseline"]))
