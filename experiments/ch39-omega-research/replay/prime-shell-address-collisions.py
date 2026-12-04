"""Reproduce the collision planes of the 32 integral gates on odd prime shells."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt


def multiply(left, right):
    w, x, y, z = left
    a, b, c, d = right
    return (w*a - x*b - y*c - z*d, w*b + x*a + y*d - z*c,
            w*c - x*d + y*a + z*b, w*d + x*c - y*b + z*a)


def squared_norm(vector):
    return sum(entry**2 for entry in vector)


def integral_gates():
    axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    signs = list(product((-1, 1), repeat=3))
    gates = []
    for left, right in product(signs, repeat=2):
        conjugate = (1, *(-x for x in right))
        columns = [multiply(multiply((1, *left), axis), conjugate) for axis in axes]
        entries = [value for column in columns for value in column]
        if all(value % 4 == 0 for value in entries):
            rows = [tuple(value // 4 for value in row) for row in zip(*columns)]
            assert all(squared_norm(row) == 1 for row in rows)
            assert all(squared_norm(col) == 1 for col in zip(*rows))
            gates.append(tuple(rows))
        else:
            assert all(abs(value) == 2 for value in entries)
    assert len(gates) == len(set(gates)) == 32
    return gates


def collision_plane(left, right, sign):
    """Each row equates two signed coordinates. An inconsistent cycle forces zero."""
    neighbors = [[] for _ in range(4)]
    for row, other in zip(left, right):
        i = next(i for i, value in enumerate(row) if value)
        j = next(j for j, value in enumerate(other) if value)
        factor = row[i] * sign * other[j]
        neighbors[i].append((j, factor))
        neighbors[j].append((i, factor))

    visited = set()
    basis = []
    for start in range(4):
        if start in visited:
            continue
        signs = {start: 1}
        pending = [start]
        consistent = True
        while pending:
            i = pending.pop()
            for j, factor in neighbors[i]:
                required = signs[i] * factor
                if j in signs:
                    consistent &= required == signs[j]
                else:
                    signs[j] = required
                    pending.append(j)
        visited.update(signs)
        if consistent:
            basis.append(tuple(signs.get(j, 0) for j in range(4)))
    return tuple(basis)


def read_ray(gate, point):
    image = tuple(sum(a*b for a, b in zip(row, point)) for row in gate)
    return min(image, tuple(-value for value in image))


def main():
    gates = integral_gates()
    collisions = defaultdict(list)
    for i, j in combinations(range(32), 2):
        for sign in (-1, 1):
            collisions[collision_plane(gates[i], gates[j], sign)].append((i, j, sign))
    assert sum(map(len, collisions.values())) == 992
    assert Counter(len(basis) for basis in collisions.keys()) == {0: 1, 2: 34}
    assert Counter(len(equations) for equations in collisions.values()) == {16: 34, 448: 1}
    profiles = Counter()
    for basis, pairs in collisions.items():
        if not basis:
            continue
        assert sorted(address for i, j, _ in pairs for address in (i, j)) == list(range(32))
        norm_type = tuple(sorted(map(squared_norm, basis)))
        same_sign = sum(sign == 1 for _, _, sign in pairs)
        profiles[norm_type, same_sign] += 1
    assert profiles == {((1, 1), 8): 6, ((1, 3), 10): 16, ((2, 2), 8): 12}
    print("Collision planes by squared-norm form and equal-output pairs:", dict(profiles))

    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        radius = isqrt(p)
        classes = Counter()
        for q in product(range(-radius, radius + 1), repeat=4):
            if squared_norm(q) == p:
                classes[len({read_ray(gate, q) for gate in gates})] += 1
        exceptional = 48*(p % 4 == 1) + 64*(p % 3 == 1)
        assert sum(classes.values()) == 8*(p + 1)
        assert classes[16] == exceptional and classes[32] == 8*(p + 1) - exceptional
        print(f"p={p}, inputs grouped by number of observed rays: {dict(classes)}")


if __name__ == "__main__":
    main()
