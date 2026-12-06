"""Count attainable class supports under simultaneous permutations of four corners."""

from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path

ADDRESSES = range(8)
PAIRS = list(combinations_with_replacement(ADDRESSES, 2))
PAIR_INDEX = {pair: i for i, pair in enumerate(PAIRS)}
IDENTITY = tuple(range(4))


def permutation(*cycles):
    result = list(IDENTITY)
    for cycle in cycles:
        for source, target in zip(cycle, cycle[1:] + cycle[:1]):
            result[source] = target
    return tuple(result)


swap = permutation((0, 1))
double = permutation((0, 1), (2, 3))
three = permutation((0, 1, 2))
four = permutation((0, 1, 2, 3))
GROUPS = {
    "trivial": [], "transposition": [swap], "double transposition": [double],
    "C3": [three], "C4": [four],
    "regular V4": [double, permutation((0, 2), (1, 3))],
    "intransitive V4": [swap, permutation((2, 3))], "S3": [swap, three],
    "D8": [four, permutation((0, 2))], "A4": [three, double], "S4": [swap, four],
}


def pair_orbits(generators):
    orbits = []
    seen = set()
    for pair in PAIRS:
        if pair in seen:
            continue
        orbit = {pair}
        todo = [pair]
        while todo:
            a, b = todo.pop()
            for g in generators:
                image = tuple(sorted((4*(a//4) + g[a%4], 4*(b//4) + g[b%4])))
                if image not in orbit:
                    orbit.add(image)
                    todo.append(image)
        orbits.append(orbit)
        seen.update(orbit)
    return orbits


@cache
def complete(active):
    return sum(1 << i for i, (a,b) in enumerate(PAIRS) if active & (1 << a) and active & (1 << b))


def submasks(available):
    current = available
    while current:
        yield current
        current = (current - 1) & available
    yield 0


@cache
def zero_edges(active):
    """Components of the orthogonality graph are singletons or complete bipartite graphs."""
    if not active:
        return (0,)
    first = active & -active
    rest = active ^ first
    graphs = list(zero_edges(rest))  # No orthogonality neighbour for the first ray.
    for extra in submasks(rest):
        left = first | extra
        for right in submasks(rest ^ extra):
            if not right:
                continue
            cross = complete(left | right) ^ complete(left) ^ complete(right)
            graphs.extend(cross | tail for tail in zero_edges(active ^ left ^ right))
    return tuple(graphs)


def projection(orbits):
    # Each of the 36 labelled pairs contributes its orbit's bit if it is nonzero.
    bits = [0]*len(PAIRS)
    for i, orbit in enumerate(orbits):
        for pair in orbit:
            bits[PAIR_INDEX[pair]] = 1 << i
    tables = []
    for offset in range(0, len(bits), 8):
        row = [0]*256
        for value in range(1, 256):
            low = value & -value
            index = offset + low.bit_length() - 1
            row[value] = row[value ^ low] | (bits[index] if index < len(bits) else 0)
        tables.append(row)

    def project(mask):
        result = 0
        for table in tables:
            result |= table[mask & 255]
            mask >>= 8
        return result
    return project


def all_supports(orbits):
    """Fix the occupied diagonal orbits, then choose any eligible off-diagonal orbits."""
    vertices = [sum(1 << a for a,b in orbit) for orbit in orbits if min(orbit)[0] == min(orbit)[1]]
    edges = [orbit for orbit in orbits if min(orbit)[0] != min(orbit)[1]]
    total = 0
    for choice in range(1, 1 << len(vertices)):
        active = sum(mask for i,mask in enumerate(vertices) if choice & (1 << i))
        count = sum(all(active & (1 << a) and active & (1 << b) for a,b in orbit) for orbit in edges)
        total += 1 << count
    return total


def check_square(project, two, total):
    witnessed = set()
    for line in Path(__file__).with_name('d8-witnesses.txt').read_text().splitlines():
        if line.startswith('#'):
            continue
        expected, *entries = map(int, line.split())
        assert len(entries) == 24
        vectors = [entries[i:i+3] for i in range(0,24,3)]
        graph = sum(1 << i for i,(a,b) in enumerate(PAIRS)
                    if sum(x*y for x,y in zip(vectors[a],vectors[b])))
        assert project(graph) == expected
        assert expected not in witnessed and expected not in two
        witnessed.add(expected)
    assert len(witnessed) == 14 and len(two) + len(witnessed) == total


def rank_five_obstruction(mask, orbits):
    """Check for two forced orthogonal planes whose complements cannot meet."""
    bit = {pair: 1 << i for i, orbit in enumerate(orbits) for pair in orbit}

    def present(i, j):
        return bool(mask & bit[tuple(sorted((i, j)))])

    # Opposite-side partners of B and C are A and D respectively. Each first
    # corner represents a doublet consisting of that corner and its successor.
    for b in (0, 4):
        for c in (2, 6):
            a, d = b ^ 4, c ^ 4
            if not (present(b, b + 1) and present(c, c + 1)):
                continue
            if any(present(i, j) for i, j in [(b, c), (a, c), (b, d)]):
                continue
            if present(a, b) == present(a, b + 1):
                continue
            if present(c, d) == present(c, d + 1):
                continue
            if present(a, d):
                return True
    return False


def check_cover_thresholds(name, orbits, pure, two, total):
    # Scaling either Gram matrix before addition avoids all cancellations.
    four = {left | right for left in two for right in two}
    if name != "intransitive V4":
        assert len(four) == total
        return
    five = {support | line for support in four for line in pure}
    exceptional = {support for support in five if rank_five_obstruction(support, orbits)}
    assert len(five) == total == 4680
    assert len(exceptional) == 64 and five - four == exceptional
    print(f"  intransitive V4: {len(four)} supports admit rank <= 4, "
          f"{len(exceptional)} have minimum rank 5")


def main():
    print('group | class count | pure supports | rank <= 2 supports | all supports')
    for name, generators in GROUPS.items():
        orbits = pair_orbits(generators)
        project = projection(orbits)
        pure = set()
        two = set()
        for active in range(1,256):
            graph = complete(active)
            pure.add(project(graph))
            two.update(project(graph ^ orthogonal) for orthogonal in zero_edges(active))
        total = all_supports(orbits)
        assert pure <= two and len(two) <= total
        if name in ('S3', 'regular V4', 'intransitive V4', 'C4', 'C3'):
            check_cover_thresholds(name, orbits, pure, two, total)
        if name == 'D8':
            check_square(project, two, total)
        print(name, len(orbits), len(pure), len(two), total, sep=' | ')


if __name__ == '__main__':
    main()
