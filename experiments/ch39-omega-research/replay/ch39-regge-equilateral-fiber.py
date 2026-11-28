"""Bound the physical Regge curvature for all 512 independent edge lengths."""

from fractions import Fraction
from itertools import combinations
from math import factorial

from flint import arb, ctx


def budgets(edge):
    result = [Fraction(0), Fraction(0)]
    for face in combinations(range(5), 3):
        a, b, c = face
        p, q = b - a, c - b
        incidence = factorial(p) * factorial(q) * factorial(5 - p - q)
        result[set(edge).issubset(face)] += Fraction(1, incidence)
    return result


def simplex_score(t):
    pi = arb.pi()
    angle_ends = (1 - 3 * t / 4).acos()
    angle_mixed = (t / (8 * (3 - t))).sqrt().acos()
    angle_fixed = ((2 - t) / (2 * (3 - t))).acos()
    area = (t * (4 - t)).sqrt() / 4
    return (arb(3).sqrt() / 4 * (17 * pi / 6 - angle_ends - 6 * angle_mixed)
            + area * (4 * pi / 3 - 3 * angle_fixed))


def verify():
    ctx.prec = 160
    for edge in [(0, 3), (1, 4)]:
        assert budgets(edge) == [Fraction(17, 12), Fraction(2, 3)]
    c = (4 * arb.pi() / 9).cos()
    critical = (2 - 6 * c) / (1 - 2 * c)
    assert arb('1.46791') < critical < arb('1.46792')
    assert critical * (8 - 3 * critical) > critical**4
    maximum = simplex_score(critical)
    assert arb('-0.032577') < maximum < arb('-0.032576')

    # Direct interval enclosure on a superset of the whole allowed interval.
    # Dyadic endpoints and radii represent every subdivision exactly.
    todo = [(arb(1) / 8, arb(13) / 8)]
    leaves = 0
    while todo:
        left, right = todo.pop()
        mid = (left + right) / 2
        t = arb(mid, (right - left) / 2)
        if simplex_score(t) < arb('-0.0325'):
            leaves += 1
        else:
            assert right - left > arb(2)**-22
            todo.extend([(left, mid), (mid, right)])

    simplex_volume_max = 1 / (24 * arb(3).sqrt())
    bound = arb('-0.0325') * (6144 / simplex_volume_max).sqrt()
    assert bound < arb('-16.42')
    regular_volume = arb(5).sqrt() / 96
    regular = simplex_score(arb(1)) * (6144 / regular_volume).sqrt()
    assert arb('-20.281') < regular < arb('-20.280')
    print("critical t and maximum local score:", critical, maximum)
    print("interval leaves:", leaves, "uniform curvature upper bound:", bound)


if __name__ == "__main__":
    verify()
