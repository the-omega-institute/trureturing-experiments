"""Check a one-edge separator forest in the periodic four-dimensional lattice."""
from collections import Counter
from itertools import permutations, product

# Lexicographic (starting vertex, omitted axis) index on the odd three-step edges.
ODD_INDICES = (
    0, 5, 10, 14, 19, 20, 24, 29, 35, 36, 40, 50, 58, 63, 65, 70, 75, 77, 82,
    85, 89, 95, 107, 108, 118, 123, 126, 130, 147, 150, 161, 167, 169, 178,
    182, 193, 213, 224, 231, 234, 241, 246, 249, 258, 260, 269, 272, 278, 283,
    284, 290, 295, 297, 302, 305, 310, 312, 316, 320, 324, 328, 332, 338, 341,
    346, 348, 354, 358, 363, 365, 368, 372, 377, 380, 387, 390, 393, 399, 402,
    405, 418, 422, 432, 439, 444, 450, 455, 459, 461, 465, 470, 482, 485, 499,
    501, 507, 509,
)


def main():
    vertices = list(product(range(4), repeat=4))
    even = {(v, axis) for v in vertices if sum(v) % 2 == 0 for axis in range(4)}
    odd = [(v, axis) for v in vertices if sum(v) % 2 for axis in range(4)]
    selected = even | {odd[i] for i in ODD_INDICES}
    assert len(even) == len(odd) == 512 and len(selected) == 609
    adjacency = {edge: set() for edge in selected}
    incidences = Counter()
    for v in vertices:
        for steps in permutations(range(4)):
            next_vertex = list(v)
            next_vertex[steps[0]] = (next_vertex[steps[0]] + 1) % 4
            first, second = (v, steps[3]), (tuple(next_vertex), steps[0])
            picked = selected.intersection((first, second))
            incidences[len(picked)] += 1
            if len(picked) == 2:
                adjacency[first].add(second)
                adjacency[second].add(first)
    assert incidences == {1: 4980, 2: 1164}
    assert all(len(adjacency[odd[i]]) == 6 for i in ODD_INDICES)
    components = []
    visited = set()
    for start in sorted(selected):
        if start in visited:
            continue
        queue, component = [start], {start}
        while queue:
            current = queue.pop()
            new = adjacency[current] - component
            component.update(new)
            queue.extend(new)
        link_count = sum(len(adjacency[e]) for e in component) // 2
        assert link_count == len(component) - 1
        components.append(len(component))
        visited.update(component)
    assert len(components) == 27
    assert (511 // 5, 3839 - len(selected)) == (102, 3230)
    print(f"{len(selected)} variables; {sum(components)-len(components)} links; "
          f"{len(components)} trees; {max(components)} variables in the largest.")
    print("Remaining section dimension:", 3839 - len(selected))


if __name__ == "__main__":
    main()
