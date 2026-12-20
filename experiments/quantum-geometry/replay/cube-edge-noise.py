"""Exact three-bit dephasing rates from independent real diagonal jumps."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

AXES = (1, 2, 4)
DIAGONALS = (3, 5, 6, 7)


def check(label, actual, expected):
    if actual != expected:
        raise AssertionError(f"{label}: got {actual}, expected {expected}")


def measurements(jumps):
    # Each term is (squared amplitude, diagonal profile).
    classes = {s: [] for s in range(1, 8)}
    for i, j in combinations(range(8), 2):
        classes[i ^ j].append(sum(w * (v[i] - v[j])**2 for w, v in jumps))
    means = {}
    for s, rates in classes.items():
        check("pairs per class", len(rates), 4)
        means[s] = Q(sum(rates), 4)
    return classes, means


def interval(edges):
    total = sum(edges)
    if 2 * max(edges) > total:
        return None
    return max(Q(total, 4), Q(total, 2) - min(edges)), Q(total, 2)


def realize(edges, target):
    # Split each axis budget into common and opposite signs on every parallel edge.
    slack = target - sum(abs(target - a) for a in edges)
    jumps = []
    for axis, a in zip(AXES, edges):
        delta = target - a
        budget = abs(delta) + slack / 3
        for sign in (1, -1):
            weight = (budget + sign * delta) / 4
            check("nonnegative intensity", weight >= 0, True)
            if not weight:
                continue
            for i in range(8):
                if i & axis == 0:
                    profile = [0] * 8
                    profile[i], profile[i ^ axis] = 1, sign
                    jumps.append((weight, profile))
    return jumps


def check_grid():
    check("unit interval", interval((1, 1, 1)), (Q(3, 4), Q(3, 2)))
    check("smallest edge active", interval((1, 3, 3)), (Q(5, 2), Q(7, 2)))
    check("unique", interval((0, 1, 1)), (1, 1))
    check("zero", interval((0, 0, 0)), (0, 0))
    check("inconsistent", interval((1, 1, 3)), None)
    realized = 0
    for edges in product(range(5), repeat=3):
        bounds = interval(edges)
        for numerator in range(26):
            target = Q(numerator, 4)
            inside = bounds is not None and bounds[0] <= target <= bounds[1]
            check("interval vs budget", inside,
                  sum(abs(target - a) for a in edges) <= target)
            if not inside:
                continue
            realized += 1
            classes, means = measurements(realize(edges, target))
            check("edge means", tuple(means[s] for s in AXES), edges)
            for s in DIAGONALS:
                check("diagonal witnesses", classes[s], [target]*4)
            if edges == (1, 1, 1) and target in bounds:
                # At t=4 log 2 the uniform input has <XXX> = 2^(-4 r7).
                check("integer exponents", [(4*r).denominator for r in classes[7]], [1]*4)
                xxx = sum(Q(1, 2)**int(4*r) for r in classes[7]) / 4
                check("three-site flip", xxx, Q(1, 8) if target == bounds[0] else Q(1, 64))
                print(f"unit edges: T={target} XXX={xxx}")
    print(f"125 edge triples, 26 targets each, {realized} exact realizations")


def check_asymmetric():
    # Two unequal jumps on disjoint parallel edges. No translation symmetry.
    jumps = [(1, (1, 2, 0, 0, 0, 0, 0, 0)), (1, (0, 0, 2, 1, 0, 0, 0, 0))]
    classes, means = measurements(jumps)
    check("edge means", tuple(means[s] for s in AXES), (Q(1, 2), Q(5, 2), Q(5, 2)))
    for s in DIAGONALS:
        check("common diagonal mean", means[s], Q(5, 2))
    for s, expected in ((3, Q(577, 1024)), (7, Q(9, 32))):
        factors = [Q(1, 2)**r for r in classes[s]]
        check("attenuation product", prod(factors), Q(1, 1024))
        check("arithmetic mean", sum(factors)/4, expected)
        print(f"difference {s}: rates={classes[s]} product={prod(factors)} mean={sum(factors)/4}")


def check_nonlocal():
    # Four-site parity profiles, each spanning more than one edge.
    jumps = [(Q(1, 2) if m == 7 else Q(1, 4),
              [(m & i).bit_count() % 2 for i in range(8)]) for m in DIAGONALS]
    classes, means = measurements(jumps)
    edges = tuple(means[s] for s in AXES)
    for s in AXES:
        check("same edge rates", classes[s], [1]*4)
    for s in DIAGONALS:
        check("nonlocal rates", classes[s], [Q(1, 2)]*4)
        check("violates local lower bound", means[s] < interval(edges)[0], True)
    print(f"nonlocal control: unit edges, T={means[7]}")


if __name__ == "__main__":
    check_grid()
    check_asymmetric()
    check_nonlocal()
