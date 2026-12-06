"""Verify the two explicit realization witnesses for every reported deep tree."""

from collections import Counter
from pathlib import Path
import json

from control import signature
from probe import COUNTS


def shape_code(tree):
    return "1" + "".join(shape_code(branch) for branch in tree) + "0"


def height(tree):
    return 1 + max(map(height, tree), default=-1)


def table_from_hex(text, order):
    assert len(text) == order * order
    table = [tuple(int(digit, 16) for digit in text[start:start+order])
             for start in range(0, len(text), order)]
    points = set(range(order))
    for x, left in enumerate(table):
        assert set(left) == points and left[x] == x
        for y, other in enumerate(table):
            assert tuple(left[z] for z in other) == tuple(table[left[y]][z] for z in left)
    return table


def cycle_sizes(row):
    unseen = set(range(len(row)))
    sizes = []
    while unseen:
        x = min(unseen)
        size = 0
        while x in unseen:
            unseen.remove(x)
            size += 1
            x = row[x]
        sizes.append(size)
    return tuple(sorted(sizes))


def colors(table):
    row_count = Counter(table)
    return [
        (cycle_sizes(row), row_count[row],
         tuple(sorted(Counter(left[x] for left in table).values())))
        for x, row in enumerate(table)
    ]


def isomorphism(first, second):
    a, b = colors(first), colors(second)
    if Counter(a) != Counter(b):
        return None
    candidates = [{y for y, color in enumerate(b) if color == a[x]} for x in range(len(a))]

    def search(mapping, used, x, y):
        if x is not None:
            pending = [(x, y)]
            while pending:
                source, target = pending.pop()
                if source in mapping:
                    if mapping[source] != target:
                        return None
                    continue
                if target in used or target not in candidates[source]:
                    return None
                mapping[source] = target
                used.add(target)
                for other, image in mapping.items():
                    pending.append((first[source][other], second[target][image]))
                    pending.append((first[other][source], second[image][target]))
        if len(mapping) == len(first):
            return mapping
        source = min((s for s in range(len(first)) if s not in mapping),
                     key=lambda s: len(candidates[s] - used))
        for target in sorted(candidates[source] - used):
            found = search(mapping.copy(), used.copy(), source, target)
            if found is not None:
                return found
        return None

    return search({}, set(), None, None)


def verify(order):
    lines = Path(f"order-{order}.txt").read_text().splitlines()
    kind, *values = lines[0].split()
    n, examined, in_tos, deep, shapes, singletons, total, groups, abelian = map(int, values)
    assert kind == "summary" and n == order
    assert (examined, total) == COUNTS[order] and examined >= in_tos >= deep
    assert groups >= abelian and len(lines) == 1 + 3*shapes and singletons == 0
    previous = ""
    distinct_indices = set()
    total_multiplicities = 0
    degrees = Counter()
    minimum = deep
    for i in range(1, len(lines), 3):
        kind, code, h, degree, count = lines[i].split()
        h, degree, count = map(int, (h, degree, count))
        assert kind == "tree" and code > previous and count >= 2
        previous = code
        total_multiplicities += count
        degrees[degree] += 1
        minimum = min(minimum, count)
        tables = []
        for line in lines[i+1:i+3]:
            witness, index, text = line.split()
            index = int(index)
            assert witness == "witness" and 1 <= index <= total and index not in distinct_indices
            distinct_indices.add(index)
            table = table_from_hex(text, order)
            tree = signature(table, set(range(order)))
            assert tree is not None and shape_code(tree) == code
            assert len(tree) == degree and height(tree) == h >= 3
            assert isomorphism(table, table) is not None
            tables.append(table)
        assert isomorphism(*tables) is None, (order, code)
    assert total_multiplicities == deep
    return {"order": order, "verified_pairs": shapes, "verified_tables": len(distinct_indices),
            "root_degree_two": degrees[2], "root_degree_over_two": shapes - degrees[2],
            "minimum_multiplicity": minimum}


if __name__ == "__main__":
    for order in COUNTS:
        print(json.dumps(verify(order)))
