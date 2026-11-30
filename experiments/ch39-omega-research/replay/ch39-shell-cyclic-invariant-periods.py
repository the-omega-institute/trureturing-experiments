"""用标准库和整数复算原十九站壳的三循环与双钟周期格。"""

from collections import Counter
from itertools import combinations, permutations, product


RADIUS_SQUARED = 867
CLOCKS = (724, 804)


def shell():
    # 按 ch39-arc-relative-determinant.py 的三段顺序重建原始站号。
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sites = outer + inner + sorted(
        point for point in product(range(30), repeat=3)
        if sum(value ** 2 for value in point) == RADIUS_SQUARED
        and point not in outer + inner
    )
    edges = {}
    for i, j in combinations(range(len(sites)), 2):
        distance = sum((x - y) ** 2 for x, y in zip(sites[i], sites[j]))
        if distance <= 804:
            edges[i, j] = distance
    return sites, edges


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def berry_numerator(pole, x, y, distance):
    """给出归一化前复数在 1、i√867 上的两个整数系数。"""
    real = RADIUS_SQUARED * (RADIUS_SQUARED + dot(pole, x) + dot(x, y) + dot(y, pole))
    volume = sum(
        pole[k] * (x[(k + 1) % 3] * y[(k + 2) % 3] - x[(k + 2) % 3] * y[(k + 1) % 3])
        for k in range(3)
    )
    sign = -1 if distance == 200 else 1
    return sign * real, -sign * volume


def ordered_edge(i, j):
    return ((i, j), 1) if i < j else ((j, i), -1)


def verify_rotation(sites, edges, pole):
    rotation = tuple(sites.index((y, z, x)) for x, y, z in sites)
    assert rotation == (3, 5, 1, 4, 0, 2, 7, 8, 6, 15, 17, 12, 18, 10, 14, 16, 9, 13, 11)
    assert all(rotation[rotation[rotation[i]]] == i for i in range(len(sites)))
    assert [i for i, j in enumerate(rotation) if i == j] == [pole]

    flipped = Counter()
    for (i, j), distance in edges.items():
        a, b = rotation[i], rotation[j]
        edge, sign = ordered_edge(a, b)
        assert edges[edge] == distance
        for clock in CLOCKS:
            assert sign * int(edges[edge] == clock) == int(distance == clock)
        original = berry_numerator(sites[pole], sites[i], sites[j], distance)
        rotated = berry_numerator(sites[pole], sites[a], sites[b], distance)
        stored = berry_numerator(sites[pole], sites[edge[0]], sites[edge[1]], distance)
        assert original != (0, 0)
        assert original == rotated == (stored[0], sign * stored[1])
        if sign == -1:
            flipped[distance] += 1
    assert sum(flipped.values()) == 34
    assert all(clock not in flipped for clock in CLOCKS)
    return rotation


def loop_chain(loop):
    chain = Counter()
    for i, j in zip(loop, loop[1:] + loop[:1]):
        edge, sign = ordered_edge(i, j)
        chain[edge] += sign
    return {edge: n for edge, n in chain.items() if n}


def chord_coordinates(chain, pole):
    return {edge: n for edge, n in chain.items() if pole not in edge}


def address(chain, edges):
    return tuple(sum(n for edge, n in chain.items() if edges[edge] == clock)
                 for clock in CLOCKS)


def determinant(first, second):
    return first[0] * second[1] - first[1] * second[0]


def coordinate_minor(first, second, rows):
    columns = (tuple(chain.get(edge, 0) for edge in rows) for chain in (first, second))
    return determinant(*columns)


def verify_periods(edges, pole, rotation):
    remaining = {edge for edge in edges if pole not in edge}
    assert len(remaining) == 117
    orbits = {}
    while remaining:
        i, j = min(remaining)
        orbit = ((i, j), (rotation[i], rotation[j]),
                 (rotation[rotation[i]], rotation[rotation[j]]))
        coords = {}
        for a, b in orbit:
            edge, sign = ordered_edge(a, b)
            coords[edge] = sign
            cycle = loop_chain((pole, a, b))
            assert cycle.keys() <= edges.keys()
            assert chord_coordinates(cycle, pole) == {edge: sign}
            assert address(cycle, edges) == address({edge: sign}, edges)
        assert len(coords) == 3 and coords.keys() <= remaining
        remaining.difference_update(coords)
        orbits[i, j] = coords

    full_address_basis = [address({edge: 1}, edges) for edge in ((0, 7), (0, 8))]
    assert full_address_basis == [(1, 0), (0, 1)]
    fixed_addresses = {edge: address(coords, edges) for edge, coords in orbits.items()}
    counts = Counter(fixed_addresses.values())
    assert counts == {(0, 0): 35, (3, 0): 2, (0, 3): 2}
    assert {edge: value for edge, value in fixed_addresses.items() if any(value)} == {
        (0, 7): (3, 0), (1, 6): (3, 0), (0, 8): (0, 3), (1, 8): (0, 3),
    }
    u, v, w = (orbits[edge] for edge in ((0, 7), (0, 8), (0, 2)))
    assert u == {(0, 7): 1, (3, 8): 1, (4, 6): 1}
    assert v == {(0, 8): 1, (3, 6): 1, (4, 7): 1}
    assert w == {(0, 2): 1, (1, 3): -1, (4, 5): 1}
    assert determinant(address(u, edges), address(v, edges)) == 9
    assert coordinate_minor(u, v, ((0, 7), (0, 8))) == 1
    # 对每个 n，第二列 nV + W 的这两行固定，钟地址则是 (0, 3n)。
    rows = ((0, 7), (0, 2))
    assert coordinate_minor(u, v, rows) == 0
    assert coordinate_minor(u, w, rows) == 1
    assert address(w, edges) == (0, 0)
    print("固定格秩", len(orbits), "轨道和地址", sorted(counts.items()))
    print("最小见证", list(u), list(v), "行列式", 9, "混合指标", -9)


def verify_control(edges, pole, rotation):
    loops = ((0, 7, 3, 6), (0, 7, 4, 6))
    chains = tuple(loop_chain(loop) for loop in loops)
    assert all(chain.keys() <= edges.keys() for chain in chains)
    addresses = tuple(address(chain, edges) for chain in chains)
    assert addresses == ((1, 1), (2, -1))
    assert determinant(*addresses) == -3
    coords = tuple(chord_coordinates(chain, pole) for chain in chains)
    assert coordinate_minor(*coords, ((3, 7), (4, 7))) == 1
    rotated = loop_chain(tuple(rotation[i] for i in loops[0]))
    assert rotated[(3, 8)] == 1 and all((3, 8) not in chain for chain in chains)
    print("破坏三循环的原始子格", loops, "地址", addresses, "行列式", -3, "混合指标", 3)


def main():
    sites, edges = shell()
    pole = sites.index((17, 17, 17))
    assert (len(sites), len(edges), pole) == (19, 135, 14)
    spokes = [distance for edge, distance in edges.items() if pole in edge]
    assert Counter(spokes) == {68: 3, 136: 9, 544: 6}
    assert {clock: sum(distance == clock for distance in edges.values())
            for clock in CLOCKS} == {724: 6, 804: 6}
    rotation = verify_rotation(sites, edges, pole)
    print("站数、边数、极点", len(sites), len(edges), pole, "旋转", rotation)
    print("两钟上链与固定 Berry 等变，反向排列边数 34")
    verify_periods(edges, pole, rotation)
    verify_control(edges, pole, rotation)


if __name__ == "__main__":
    main()
