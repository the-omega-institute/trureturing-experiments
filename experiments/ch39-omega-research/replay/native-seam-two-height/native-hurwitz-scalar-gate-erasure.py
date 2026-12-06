"""Verify the fixed one-erasure lower bound for 64 native scalar gates."""

from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
BUDGET = 9


@cache
def compositions(total, entries):
    if entries == 1:
        return ((total,),)
    return tuple((first, *tail) for first in range(total+1)
                 for tail in compositions(total-first, entries-1))


def build_pencils(tests):
    pools = set(first for first, _ in tests.values())
    pencils = []
    while pools:
        chosen = min(pools, key=lambda labels: tuple(sorted(labels)))
        left = tuple(sorted((labels for labels in pools if labels == chosen or not labels & chosen),
                            key=lambda labels: tuple(sorted(labels))))
        assert len(left) == 4
        pools.difference_update(left)
        right = tuple(sorted({b for a, b in tests.values() if a in left},
                             key=lambda labels: tuple(sorted(labels))))
        assert len(right) == 4
        assert len({(left.index(a), right.index(b)) for a,b in tests.values() if a in left}) == 16
        pencils.append((left, right))
    assert len(pencils) == 3
    return pencils


def labels_for(pencils, side, gates):
    labels = []
    for gate in gates:
        vec = []
        for pencil in pencils:
            labels_here = [j for j, layer in enumerate(pencil[side]) if gate in layer]
            assert len(labels_here) == 1
            vec.append(labels_here[0])
        labels.append(tuple(vec))
    assert len(set(labels)) == len(labels)
    return labels


def feasible_marginals(labels):
    differences = [
        tuple((k, a, b) for k,(a,b) in enumerate(zip(left,right,strict=True)) if a != b)
        for left, right in combinations(labels, 2)
    ]
    differences.sort(key=len)
    result = {}
    for counts in compositions(BUDGET, 3):
        profiles = []
        for weights in product(*(compositions(c,4) for c in counts)):
            if all(sum(weights[k][a]+weights[k][b] for k,a,b in difference) >= 2
                   for difference in differences):
                profiles.append(weights)
        if profiles:
            result[counts] = profiles
    return result


@cache
def matrices(row_sums, column_sums):
    if not row_sums:
        return ((),) if not any(column_sums) else ()
    result = []
    for row in compositions(row_sums[0],4):
        if all(count <= cap and count <= 2 for count, cap in zip(row,column_sums,strict=True)):
            rest = tuple(cap-count for count,cap in zip(row,column_sums,strict=True))
            result.extend((row,*tail) for tail in matrices(row_sums[1:],rest))
    return tuple(result)


def check_lower(readings):
    grade = [g for g,value in enumerate(readings[0,0]) if value != 1]
    assert len(grade) == 32
    first_class = {0,3,5,6}
    groups = (tuple(g for g in grade if g//8 in first_class),
              tuple(g for g in grade if g//8 not in first_class))
    assert tuple(map(len,groups)) == (16,16)
    tests = {q:tuple(frozenset(g for g in group if row[g] == 4) for group in groups)
             for q,row in readings.items() if all(row[g] != 1 for g in grade)}
    assert len(tests) == 48
    pencils = build_pencils(tests)
    left_labels, right_labels = (labels_for(pencils,i,groups[i]) for i in (0,1))
    left_profiles = feasible_marginals(left_labels)
    right_profiles = feasible_marginals(right_labels)
    count = 0
    for sums, left_group in left_profiles.items():
        for left, right in product(left_group,right_profiles.get(sums,())):
            # Cross-family distance is the two weights minus twice their
            # shared selected cells, with multiplicities retained.
            thresholds = []
            for a, b in product(left_labels,right_labels):
                weight = sum(left[k][a[k]]+right[k][b[k]] for k in range(3))
                limit = (weight-2)//2
                thresholds.append((limit,a,b))
            thresholds.sort()
            for table in product(*(matrices(a,b) for a,b in zip(left,right,strict=True))):
                count += 1
                assert any(table[0][a[0]][b[0]]+table[1][a[1]][b[1]]
                           +table[2][a[2]][b[2]] > limit for limit,a,b in thresholds)
    profile_counts = (sum(map(len,left_profiles.values())),sum(map(len,right_profiles.values())))
    assert profile_counts == (100,100) and count == 988416
    print("Marginal profiles",*profile_counts)
    print("Excluded integer tables",count)


def main():
    native = run_path(str(ROOT/'native-hurwitz-scalar-gate-budget.py'))
    readings = native['signatures'](native['native_core'](),native['gate_pairs']())
    # Count weight below the threshold of eight queries in either 16-gate shift.
    for singles in range(8):
        remaining = 16-singles-int(singles == 0)
        doubletons = min(remaining,comb(7-singles,2))
        assert singles+2*doubletons+3*(remaining-doubletons) >= 30 > 7*4
    check_lower(readings)
    fixed = ((0,0),(0,3),(1,1),(1,3),(2,0),(2,1),(4,4),(4,7),(4,9),(4,10),
             (0,4),(0,7),(0,9),(0,10),(4,5),(4,6),(4,8),(4,11),
             (0,5),(0,6),(0,8),(0,11),(4,0),(4,1),(4,2),(4,3))
    assert min(sum((readings[q][a]==4)!=(readings[q][b]==4) for q in fixed)
               for a,b in combinations(range(64),2)) == 2
    print("PASS 64 gates: 26 fixed settings with one known erasure")


if __name__ == '__main__':
    main()
