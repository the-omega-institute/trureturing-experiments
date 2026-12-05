"""Reversible three-frame membership tests used by robin-ray-dictionaries.py."""

from collections import Counter
from itertools import product


def dimension_by_depth(table):
    # The residual after a prefix is its set of accepting suffixes.
    previous = {frozenset(table): 1}
    widths = [1]
    for _ in range(3):
        needs = Counter()
        for gate in range(64):
            total = Counter()
            for suffixes, dimension in previous.items():
                target = frozenset(word[1:] for word in suffixes if word[0] == gate)
                total[target] += dimension
            needs |= total  # pointwise maximum over the 64 gates
        previous = needs
        widths.append(sum(needs.values()))
    return widths


def complete(mapping, inputs, outputs):
    inputs, outputs = sorted(inputs), sorted(outputs)
    assert len(inputs) == len(outputs)
    mapping.update(zip(inputs, outputs))


def tight_register(table):
    first = sorted({a for a, _, _ in table})
    last = sorted({c for _, _, c in table})
    assert len(first) == len(last) == 41
    left = {a: i for i, a in enumerate(first, 1)}
    right = {c: i for i, c in enumerate(last, 43)}
    start, accepted = 0, 42
    states = set(range(84))
    gates = []
    for gate in range(64):
        mapping = {start: left.get(gate, start), right.get(gate, accepted): accepted}
        for a, b, c in table:
            if b == gate:
                assert left[a] not in mapping and right[c] not in mapping.values()
                mapping[left[a]] = right[c]
        # All remaining left inputs go to left outputs.
        unused_left = sorted(set(range(42)) - mapping.keys())
        open_left = sorted(set(range(42)) - set(mapping.values()))
        complete(mapping, unused_left, open_left[:len(unused_left)])
        complete(mapping, states - mapping.keys(), states - set(mapping.values()))
        gates.append(mapping)
    return start, {accepted}, gates


def broad_register(table):
    # A state's mask specifies the final gates that must produce acceptance.
    masks = [[tuple(c for c in range(64) if (a, b, c) in table)
              for b in range(64)] for a in range(64)]
    capacities = Counter()
    for gate in range(64):
        capacities |= Counter(masks[a][gate] for a in range(64))
    assert capacities.pop(()) == 59
    labels = [()] * 59
    for mask, copies in sorted(capacities.items()):
        labels.extend([mask] * copies)
    assert len(labels) == 148
    active = [sum(gate in mask for mask in labels) for gate in range(64)]
    # The last two states supply the missing preimages of the three accepting states.
    for threshold in (3, 2):
        labels.append(tuple(gate for gate, count in enumerate(active) if count < threshold))
    assert all(sum(gate in label for label in labels) == 3 for gate in range(64))
    start, accepting = 1, {0, 148, 149}
    # Seven actual first gates share states with second-step masks. This
    # finite certificate keeps the other 57 first-gate states at empty masks.
    singleton = {30: 30, 61: 0, 63: 1, 0: 2, 1: 4, 2: 3, 3: 5}
    first = {a: labels.index((digit,)) for a, digit in singleton.items()}
    remaining = iter(range(2, 59))
    for a in range(64):
        if a not in first:
            first[a] = next(remaining)
    gates = []
    for gate in range(64):
        mapping = {start: first[gate]}
        used = set(mapping.values())
        for a in range(64):
            desired = gate in labels[first[a]]
            image = next(index for index, label in enumerate(labels[:148])
                         if label == masks[a][gate] and (index in accepting) == desired
                         and index not in used)
            mapping[first[a]] = image
            used.add(image)
        for desired in (False, True):
            sources = {i for i, label in enumerate(labels)
                       if (gate in label) == desired and i not in mapping}
            targets = {i for i in range(150) if (i in accepting) == desired and i not in used}
            complete(mapping, sources, targets)
        gates.append(mapping)
    return start, accepting, gates


def verify(addresses, constructor, expected):
    table = {(q // 4096 % 64, q // 64 % 64, q % 64) for q in addresses}
    start, accepting, gates = constructor(table)
    widths = dimension_by_depth(table)
    assert widths == expected
    states = set(range(widths[-1]))
    assert len(gates) == 64
    assert all(set(gate) == set(gate.values()) == states for gate in gates)
    for word in product(range(64), repeat=3):
        state = start
        for digit in word:
            state = gates[digit][state]
        assert (state in accepting) == (word in table)
    print(len(table), "members, layer widths", widths, "all", 64**3, "words classified")


def check_membership_registers(tight, broad):
    verify(tight, tight_register, [1, 42, 83, 84])
    verify(broad, broad_register, [1, 64, 148, 150])
