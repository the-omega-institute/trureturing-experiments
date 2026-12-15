"""Verify the A5 classes, automorphisms and exact projective trace averages."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json


def compose(left, right):
    return tuple(left[i] for i in right)


def inverse(value):
    return tuple(value.index(i) for i in range(5))


def even(value):
    return sum(value[i] > value[j] for i in range(5) for j in range(i + 1, 5)) % 2 == 0


def conjugacy_class(value, group):
    return frozenset(compose(conjugator, compose(value, inverse(conjugator)))
                     for conjugator in group)


def times(left, right):
    """Multiply integer coefficient pairs in Z[sqrt(5)]."""
    a, b = left
    c, d = right
    return a * c + 5 * b * d, a * d + b * c


def verify_a5():
    symmetric = tuple(permutations(range(5)))
    alternating = tuple(value for value in symmetric if even(value))
    identity = tuple(range(5))
    involution = (1, 0, 3, 2, 4)
    three_cycle = (1, 2, 0, 3, 4)
    five_cycle = (1, 2, 3, 4, 0)
    five_cycle_squared = compose(five_cycle, five_cycle)
    classes = tuple(conjugacy_class(value, alternating) for value in
                    (identity, involution, three_cycle, five_cycle, five_cycle_squared))
    assert tuple(map(len, classes)) == (1, 15, 20, 12, 12)
    assert frozenset.union(*classes) == frozenset(alternating)
    involutions = classes[1]
    sylow_groups = tuple(frozenset({identity, *(g for g in involutions if g[i] == i)})
                         for i in range(5))
    assert all(len(group) == 4 and all(compose(a, b) in group for a, b in product(group, repeat=2))
               for group in sylow_groups)
    assert sum(len(group) - 1 for group in sylow_groups) == len(involutions)
    assert set().union(*(group - {identity} for group in sylow_groups)) == involutions
    for g in involutions:
        centralizer = frozenset(h for h in alternating if compose(h, g) == compose(g, h))
        assert centralizer == next(group for group in sylow_groups if g in group)

    automorphisms = set()
    swaps = Counter()
    for conjugator in symmetric:
        pullback = {g: compose(conjugator, compose(g, inverse(conjugator))) for g in alternating}
        automorphisms.add(tuple(pullback.values()))
        swappable = pullback[five_cycle] in classes[4]
        assert swappable == (not even(conjugator))
        assert all(pullback[g] in classes[4 if swappable else 3] for g in classes[3])
        assert all(pullback[g] in classes[3 if swappable else 4] for g in classes[4])
        assert all(pullback[g] in cls for cls in classes[:3] for g in cls)
        swaps[swappable] += 1
    assert len(automorphisms) == 120 and swaps == {False: 60, True: 60}
    return classes


def average(classes, twisted):
    # Each pair is twice the squared trace of either SU(2) lift.
    trace_squares = ((8, 0), (0, 0), (2, 0), (3, 1), (3, -1))
    rational, irrational = 0, 0
    for index, group in enumerate(classes):
        value = (1, 0)
        for swap in twisted:
            column = 7 - index if swap and index in (3, 4) else index
            value = times(value, trace_squares[column])
        rational += len(group) * value[0]
        irrational += len(group) * value[1]
    assert irrational == 0
    return Fraction(rational, 60 * 2**len(twisted))


def main():
    classes = verify_a5()
    averages = {}
    for size in range(1, 4):
        for twists in product((False, True), repeat=size):
            label = "".join("o" if twist else "i" for twist in twists)
            averages[label] = average(classes, twists)
            expected = {1: 1, 2: 2, 3: 5}[size] if len(set(twists)) == 1 else {2: 1, 3: 2}[size]
            assert averages[label] == expected
    result = {
        "A5_class_sizes": list(map(len, classes)),
        "class_preserving_automorphisms": 60,
        "class_swapping_automorphisms": 60,
        "diagonal_projective_commutant_dimensions": {label: int(value) for label, value in averages.items()},
        "independent_A5_blocks": {"1+1+1": [1], "2+1": [1, 2]},
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
