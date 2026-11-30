"""十九站原图上，实际球面弧长双钟谐流周期格的整数证书。"""

from itertools import combinations, permutations, product
from math import gcd


CLOCK_CLASSES = (724, 804)


def shell_graph():
    """按 ch39-arc-relative-determinant.py 的编号和截止重建原图。"""
    radius_squared = 867
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    first_sites = outer + inner
    sites = first_sites + [
        site for site in product(range(30), repeat=3)
        if sum(x * x for x in site) == radius_squared and site not in first_sites
    ]
    edges = {}
    for (tail, x), (head, y) in combinations(enumerate(sites), 2):
        distance = sum((a - b) ** 2 for a, b in zip(x, y, strict=True))
        if distance <= 804:
            edges[tail, head] = distance
    return sites, edges


def reachable_vertices(vertex_count, edges, excluded):
    neighbors = [[] for _ in range(vertex_count)]
    for (tail, head), distance in edges.items():
        if distance not in excluded:
            neighbors[tail].append(head)
            neighbors[head].append(tail)

    seen = {0}
    pending = [0]
    while pending:
        for vertex in neighbors[pending.pop()]:
            if vertex not in seen:
                seen.add(vertex)
                pending.append(vertex)
    return seen


def verify():
    sites, edges = shell_graph()
    distances = set(edges.values())
    assert (len(sites), len(edges), len(distances)) == (19, 135, 23)
    assert {12, 68, 136, *CLOCK_CLASSES} <= distances

    # 两组合并系数和其余每个非钟系数的支撑类别。
    ordinary_classes = sorted(distances - {12, 68, 136, *CLOCK_CLASSES})
    coefficient_supports = [(12, 136), (68, 136)]
    coefficient_supports.extend((d,) for d in ordinary_classes)
    assert len(coefficient_supports) == 20
    clock_classes = set(CLOCK_CLASSES)
    all_vertices = set(range(len(sites)))
    assert reachable_vertices(len(sites), edges, clock_classes) == all_vertices
    for support in coefficient_supports:
        excluded = clock_classes.union(support)
        assert reachable_vertices(len(sites), edges, excluded) == all_vertices, support

    # 两条有向基本环分别经过 (0,7) 和 (0,8)，回路余边经过极点。
    pole = sites.index((17, 17, 17))
    assert all(
        edges[min(i, pole), max(i, pole)] not in clock_classes
        for i in all_vertices - {pole}
    )
    addresses = []
    for head in (7, 8):
        walk = (0, head, pole, 0)
        signed_distances = [
            (edges[min(u, v), max(u, v)], 1 if u < v else -1)
            for u, v in zip(walk, walk[1:])
        ]
        addresses.append(tuple(
            sum(sign for distance, sign in signed_distances if distance == d)
            for d in CLOCK_CLASSES
        ))
    assert addresses == [(1, 0), (0, 1)]

    clock_counts = [0, 0]
    divergences = [[0] * len(sites) for _ in CLOCK_CLASSES]
    generator = []
    for (tail, head), distance in edges.items():
        generator.append(int(distance == 724) - int(distance == 804))
        for index, clock in enumerate(CLOCK_CLASSES):
            if distance == clock:
                clock_counts[index] += 1
                divergences[index][tail] -= 1
                divergences[index][head] += 1
    assert clock_counts == [6, 6]
    assert divergences[0] == divergences[1] == [-1] * 6 + [2] * 3 + [0] * 10
    assert gcd(*generator) == 1
    address = tuple(
        sum(value for value, distance in zip(generator, edges.values(), strict=True) if distance == d)
        for d in CLOCK_CLASSES
    )
    assert address == (6, -6)

    print("站点、顺向边、弧长类", len(sites), len(edges), len(distances))
    print("各余图到达站数", len(all_vertices), "仅删两钟；另删各组", coefficient_supports)
    print("两条基本环的钟地址", addresses)
    print("两组钟边数、共同散度", clock_counts, divergences[0])
    print("由连通证书和弧角关系得整周期秩 1，原始生成元 χ724−χ804，钟地址", address)


if __name__ == "__main__":
    verify()
