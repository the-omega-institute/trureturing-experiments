"""Check the smallest classical tag for one fixed Bell preparation."""
from collections import Counter
from itertools import product
from pathlib import Path
import runpy

native = runpy.run_path(str(Path(__file__).with_name("native_intermediate_pulses.py")))
alphabet = native["alphabet"]
first = native["u"]
multiply = native["multiply"]
conjugate = native["conjugate"]


def rotated_index(gate):
    numerator = multiply(multiply(conjugate(first), gate), first)
    assert all(x % 4 == 0 for x in numerator)
    return alphabet.index(tuple(x // 4 for x in numerator))


rot = [rotated_index(gate) for gate in alphabet]
assert rot == [5, 7, 1, 3, 4, 6, 0, 2]
fixed = {i for i, image in enumerate(rot) if i == image}
pulses = list(product(range(8), repeat=2))
moving = [p for p in pulses if any(i != rot[i] for i in p)]


def overlap(first_pulse, rotated_pulse):
    for i, j in zip(first_pulse, rotated_pulse):
        if sum(a * b for a, b in zip(alphabet[i], alphabet[rot[j]])) == 0:
            return False
    return True


def compatible(x, y):
    return not overlap(x, y) and not overlap(y, x)


def members(bits):
    while bits:
        first_bit = bits & -bits
        yield first_bit.bit_length() - 1
        bits -= first_bit


neighbors = [sum(1 << j for j, y in enumerate(moving) if x != y and compatible(x, y))
             for x in moving]


def maximal_classes(group, possible, excluded):
    """Bron-Kerbosch search on pairwise compatible labels."""
    if not possible:
        if not excluded:
            yield [moving[i] for i in members(group)]
        return
    pivot = max(members(possible | excluded),
                key=lambda v: (neighbors[v] & possible).bit_count())
    for v in members(possible & ~neighbors[pivot]):
        bit = 1 << v
        yield from maximal_classes(group | bit, possible & neighbors[v], excluded & neighbors[v])
        possible ^= bit
        excluded |= bit


inventory = Counter()
for cell in maximal_classes(0, (1 << len(moving)) - 1, 0):
    boundary = [p for p in cell if any(i in fixed for i in p)]
    inventory[len(cell), len(boundary)] += 1
    if len(boundary) == 3:
        # The only additional point lies outside a full moving row or column,
        # on the fixed boundary. Use both coordinate orders.
        fits = False
        for ordered in (cell, [(j, i) for i, j in cell]):
            for row in set(range(8)) - fixed:
                outside = [p for p in ordered if p[0] != row]
                if len(outside) == 1 and outside[0][0] in fixed:
                    fits = True
        assert fits
assert inventory == {(5, 2): 2772, (9, 3): 72}

rows = [0, 1, 2, 5, 6, 7]
extras = [(3, 0), (4, 0), (4, 1), (3, 1), (3, 2), (4, 2)]
tags = [[(i, j) for j in range(8)] + [extra] for i, extra in zip(rows, extras)]
tags.extend([[(3, j), (4, j)] for j in [5, 6, 7]])
assert sorted(p for cell in tags for p in cell) == sorted(moving)
assert all(compatible(x, y) for cell in tags for x in cell for y in cell)
print("Maximal classes by (size, number of boundary labels):", sorted(inventory.items()))
print("Nine-tag partition sizes:", [len(cell) for cell in tags])
