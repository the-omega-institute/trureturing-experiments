"""Independent table, orbit, and isomorphism checks for the order-eight controls."""

from collections import Counter
from itertools import permutations
from pathlib import Path
import json


def signature(table, carrier):
    if len(carrier) == 1:
        return ()
    remaining = set(carrier)
    children = []
    while remaining:
        first = min(remaining)
        orbit = {first}
        queue = [first]
        for y in queue:
            for x in carrier:
                z = table[x][y]
                assert z in carrier
                if z not in orbit:
                    orbit.add(z)
                    queue.append(z)
        if orbit == carrier:
            return None
        child = signature(table, orbit)
        if child is None:
            return None
        children.append(child)
        remaining.difference_update(orbit)
    return tuple(sorted(children))


def run():
    points = range(8)
    # T(b) = b + N(b), with N shifting bits toward bit zero.
    cyclic = [[(2*x - y) % 8 for y in points] for x in points]
    binary = [[(x >> 1) ^ y ^ (y >> 1) for y in points] for x in points]
    for table in (cyclic, binary):
        for x in points:
            assert table[x][x] == x
            assert sorted(table[x]) == list(points)
            for y in points:
                for z in points:
                    assert table[x][table[y][z]] == table[table[x][y]][table[x][z]]
    tested = 0
    isomorphisms = 0
    for f in permutations(points):
        tested += 1
        isomorphisms += all(
            f[cyclic[x][y]] == binary[f[x]][f[y]] for x in points for y in points
        )
    assert (tested, isomorphisms) == (40320, 0)
    expected = ()
    for _ in range(3):
        expected = (expected, expected)
    signatures = [signature(table, set(points)) for table in (cyclic, binary)]
    assert signatures == [expected, expected]
    counts = Counter(signatures)
    assert counts == {expected: 2}
    counts.subtract(signatures[1:])
    assert [tree for tree, count in counts.items() if count == 1] == [expected]
    counts.update(signatures[1:])
    assert not [tree for tree, count in counts.items() if count == 1]
    Path("affine-controls.bin").write_bytes(
        bytes(value for table in (cyclic, binary) for row in table for value in row)
    )
    print(json.dumps({"control_tree": expected, "bijections_examined": tested,
                      "isomorphisms": isomorphisms, "multiplicities": [2, 1, 2],
                      "singleton_counts": [0, 1, 0]}))


if __name__ == "__main__":
    run()
