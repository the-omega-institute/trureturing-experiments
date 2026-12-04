"""Reproduce the greedy tree and six-trial obstruction on 288 native operators."""
from collections import Counter
from functools import cache
from pathlib import Path
import runpy


def candidate_sets(rows):
    columns = []
    for readings in zip(*rows):
        groups = {}
        for index, value in enumerate(readings):
            groups[value] = groups.get(value, 0) | (1 << index)
        columns.append(groups)
    return columns


def branches(candidates, column):
    groups = [candidates & group for group in column.values()]
    return sorted((group for group in groups if group), key=int.bit_count, reverse=True)


def plans(candidates, columns):
    choices = []
    for index, column in enumerate(columns):
        groups = branches(candidates, column)
        if len(groups) > 1:
            sizes = tuple(group.bit_count() for group in groups)
            choices.append((sizes, index, groups))
    return sorted(choices)


def main():
    source = Path(__file__).with_name("native-fixed-suffix-traces.py")
    rows = runpy.run_path(str(source))["trace_rows"]()
    columns = candidate_sets(rows)
    roots = columns[0]
    histogram = Counter()

    def greedy(candidates, depth):
        if candidates.bit_count() == 1:
            histogram[depth] += 1
            return
        for child in plans(candidates, columns)[0][2]:
            greedy(child, depth + 1)

    for candidates in roots.values():
        greedy(candidates, 1)

    @cache
    def feasible(candidates, depth):
        size = candidates.bit_count()
        if size <= 1:
            return True
        if depth == 0 or size > 7**depth:
            return False
        for sizes, _, groups in plans(candidates, columns):
            if sizes[0] <= 7**(depth - 1) and all(feasible(g, depth - 1) for g in groups):
                return True
        return False

    values = sorted(roots)
    sizes = [roots[v].bit_count() for v in values]
    vector = [feasible(roots[v], 5) for v in values]
    leaves = [histogram[d] for d in range(1, 8)]
    total = sum(d * count for d, count in histogram.items())
    expected = ([-4,-2,-1,0,1,2,4], [1,16,64,126,64,16,1],
                [True,True,True,False,True,True,True], [2,0,30,64,116,60,16], 1400)
    if (values, sizes, vector, leaves, total) != expected:
        raise ArithmeticError("Adaptive suffix certificate disagrees with the printed table")
    print("Greedy leaves by depth", leaves, "total trials", total)
    print("First outcomes", values, "group sizes", sizes, "five further trials", vector)


if __name__ == "__main__":
    main()
