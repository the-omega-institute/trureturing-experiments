"""Audit the tetrahedral witnesses with exact character averages over A4."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product


VERTICES = tuple(range(4))
IDENTITY = VERTICES
PAULI = tuple(product(range(2), repeat=2))
PAULI_IDENTITY = (0, 0)


def compose(left, right):
    return tuple(left[image] for image in right)


def inverse(permutation):
    return tuple(permutation.index(vertex) for vertex in VERTICES)


def conjugate(element, by):
    return compose(compose(by, element), inverse(by))


def is_even(permutation):
    inversions = sum(permutation[i] > permutation[j] for i, j in combinations(VERTICES, 2))
    return inversions % 2 == 0


def fixed_points(permutation):
    return tuple(vertex for vertex in VERTICES if permutation[vertex] == vertex)


def average(values):
    values = list(values)
    return Fraction(sum(values), len(values))


def audit_group(group):
    klein = frozenset(g for g in group if compose(g, g) == IDENTITY)
    classes = {
        frozenset(conjugate(g, by) for by in group)
        for g in group
    }
    assert sorted(map(len, classes)) == [1, 3, 4, 4]
    nonidentity_classes = classes - {frozenset({IDENTITY})}
    normal_subgroups = set()
    for size in range(len(classes)):
        for selected in combinations(nonidentity_classes, size):
            candidate = frozenset({IDENTITY}).union(*selected)
            if all(compose(a, b) in candidate for a, b in product(candidate, repeat=2)):
                normal_subgroups.add(candidate)
    assert normal_subgroups == {frozenset({IDENTITY}), klein, group}

    order_three = group - klein
    stabilizers = {frozenset(g for g in group if g[vertex] == vertex) for vertex in VERTICES}
    cyclic_subgroups = {frozenset({IDENTITY, g, compose(g, g)}) for g in order_three}
    assert len(stabilizers) == 4 and stabilizers == cyclic_subgroups
    for subgroup in stabilizers:
        fixed = set.intersection(*(set(fixed_points(g)) for g in subgroup))
        assert len(fixed) == 1
        vertex = next(iter(fixed))
        for g in group:
            target = frozenset(conjugate(h, g) for h in subgroup)
            assert target == frozenset(h for h in group if h[g[vertex]] == g[vertex])

    qubit_trace_squared = {g: len(fixed_points(g)) for g in group}
    assert Counter(qubit_trace_squared.values()) == {4: 1, 0: 3, 1: 8}
    triplet = {g: trace - 1 for g, trace in qubit_trace_squared.items()}
    assert average(triplet.values()) == 0
    assert average(trace**2 for trace in triplet.values()) == 1
    assert average(trace**2 for trace in qubit_trace_squared.values()) == 2

    # In this independent cross-check the triplet and the three characters of
    # A4/V4 exhaust the ordinary irreducibles by their degree-squared sum.
    assert 3**2 + 3 == len(group)
    graph_candidates = [
        (pairs, triplets, 1 + 2 * pairs - triplets, 1 - pairs)
        for pairs in range(8)
        for triplets in range(6)
        if 2 * pairs + 3 * triplets == 15
    ]
    assert graph_candidates == [(0, 5, -4, 1), (3, 3, 4, -2), (6, 1, 12, -5)]
    assert all(min(half_turn, third_turn) < 0 for _, _, half_turn, third_turn in graph_candidates)
    return qubit_trace_squared, graph_candidates


def pauli_trace_squared(label):
    return 4 if label == PAULI_IDENTITY else 0


def signed_permutation_trace_squared(permutation, signs):
    return sum(signs[vertex] for vertex in fixed_points(permutation)) ** 2


def audit_signs(group):
    signs = {entries for entries in product((1, -1), repeat=4) if entries[0] == 1}
    for left, right in product(signs, repeat=2):
        assert tuple(a * b for a, b in zip(left, right)) in signs
    for permutation, entries in product(group, signs):
        permuted = tuple(entries[vertex] for vertex in inverse(permutation))
        assert tuple(permuted[0] * value for value in permuted) in signs
    for i, j in combinations(VERTICES, 2):
        assert any(entries[i] != entries[j] for entries in signs)
    return signs


def audit_witness(qubit_traces, kernel, cell_trace_squared, expected):
    # Each pair (g, n) labels one element. Averaging the adjoint character
    # over the joint group also computes the fixed dimension on the cell.
    elements = list(product(qubit_traces, kernel))
    kernel_dim = average(cell_trace_squared(IDENTITY, n) for n in kernel)
    cell_dim = average(cell_trace_squared(g, n) for g, n in elements)
    joint_dim = average(qubit_traces[g] * cell_trace_squared(g, n) for g, n in elements)
    observed = (len(elements), len(kernel), kernel_dim, cell_dim, joint_dim)
    assert observed == expected, observed
    return dict(zip(
        ("joint_order", "kernel_order", "kernel_fixed_dim", "cell_fixed_dim", "joint_fixed_dim"),
        map(int, observed),
    ))


def main():
    group = frozenset(g for g in permutations(VERTICES) if is_even(g))
    qubit_traces, graph_candidates = audit_group(group)
    signs = audit_signs(group)
    witnesses = {
        "scalar_kernel": audit_witness(
            qubit_traces,
            tuple(product(PAULI, repeat=2)),
            lambda g, n: pauli_trace_squared(n[0]) * pauli_trace_squared(n[1]),
            (192, 16, 1, 1, 1),
        ),
        "matrix_kernel": audit_witness(
            qubit_traces,
            PAULI,
            lambda g, n: qubit_traces[g] * pauli_trace_squared(n),
            (48, 4, 4, 1, 2),
        ),
        "four_lines": audit_witness(
            qubit_traces, signs, signed_permutation_trace_squared, (96, 8, 4, 1, 2)
        ),
    }
    print(json.dumps({
        "a4_order": len(group),
        "normal_subgroup_orders": [1, 4, 12],
        "index_four_stabilizers": 4,
        "graph_candidates_pairs_triplets_half_turn_third_turn": graph_candidates,
        "trace_averages": witnesses,
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
