"""Replay finite monodromy and stable graphs for the elliptic triple cover."""

from collections import Counter
from itertools import product

SHEETS = (0, 1, 2)


def monodromy_orbits(sheets, shifts):
    reachable = {
        sum(shift * power for shift, power in zip(shifts, powers)) % 3
        for powers in product(SHEETS, repeat=len(shifts))
    }
    return tuple(sorted({
        tuple(sorted((sheet + shift) % 3 for shift in reachable))
        for sheet in sheets
    }))


def cut_component(sheets, filled_punctures):
    # Both base pieces before capping are surfaces of Euler characteristic -1.
    caps = sum(len(monodromy_orbits(sheets, (shift,))) for shift in filled_punctures)
    euler = -len(sheets) + caps
    # The lifted collision loop has identity monodromy.
    ends = len(monodromy_orbits(sheets, (0,)))
    twice_genus = 2 - ends - euler
    assert twice_genus >= 0 and twice_genus % 2 == 0
    return twice_genus // 2, ends


def graph_components(vertex_count, edges):
    groups = [{vertex} for vertex in range(vertex_count)]
    for left, right in edges:
        left_group = next(group for group in groups if left in group)
        right_group = next(group for group in groups if right in group)
        if left_group is not right_group:
            left_group.update(right_group)
            groups.remove(right_group)
    return len(groups)


def check():
    branch_shifts = (1, 2)
    assert sum(branch_shifts) % 3 == 0
    assert monodromy_orbits(SHEETS, branch_shifts) == (SHEETS,)
    tail = cut_component(SHEETS, branch_shifts)
    assert tail == (0, 3)

    signatures = Counter()
    nontrivial_kernels = Counter()
    for a, b in product(SHEETS, repeat=2):
        core = monodromy_orbits(SHEETS, (a, b))
        core_pieces = tuple(cut_component(orbit, ()) for orbit in core)
        pieces = (tail, *core_pieces)

        # Every boundary lift has one sheet and joins core to the same tail.
        edges = [
            (0, core_vertex)
            for sheet in SHEETS
            for core_vertex, orbit in enumerate(core, start=1)
            if sheet in orbit
        ]
        vertices = len(pieces)
        nodes = len(edges)
        assert nodes == 3
        assert graph_components(vertices, edges) == 1
        assert sum(ends for _, ends in pieces) == 2 * nodes
        cycles = nodes - vertices + 1
        bridges = sum(
            graph_components(vertices, edges[:index] + edges[index + 1:]) == 2
            for index in range(nodes)
        )
        arithmetic_genus = sum(genus for genus, _ in pieces) + cycles
        cut_euler = sum(2 - 2 * genus - ends for genus, ends in pieces)
        smooth_euler = 3 * 0 - sum(3 - 1 for _ in branch_shifts)
        assert cut_euler == smooth_euler == 2 - 2 * arithmetic_genus == -4

        if (a, b) == (0, 0):
            assert core_pieces == ((1, 1), (1, 1), (1, 1))
            assert (cycles, bridges) == (0, 3)
        else:
            assert core_pieces == ((1, 3),)
            assert (cycles, bridges) == (2, 0)
            kernel = tuple(
                (i, j) for i, j in product(SHEETS, repeat=2) if (a * i + b * j) % 3 == 0
            )
            assert len(kernel) == 3
            nontrivial_kernels[kernel] += 1

        # The continuous Laplace estimate in the note gives c - 1.
        positive_to_zero = vertices - 1
        signatures[(vertices, nodes, arithmetic_genus, positive_to_zero)] += 1
        print(
            f"T=({a},{b}) pieces(genus,cusps)={pieces} edges={edges} "
            f"b1={cycles} bridges={bridges} pa={arithmetic_genus} "
            f"positive_to_zero={positive_to_zero}"
        )

    assert signatures == {(4, 3, 3, 3): 1, (2, 3, 3, 1): 8}
    assert sorted(nontrivial_kernels.values()) == [2, 2, 2, 2]
    print("9 root branches, 4 nontrivial character kernels, 2 graph types")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are enabled.")
    check()
