"""十九站弧图的全部有理横交点，以及识别场值后的边界响应下界。"""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

model = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
sites, dot = model["sites"], model["dot"]
edges = [(i, j, d) for i, j, d, _ in model["edges"]]


def cross(a, b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def inside(edge, direction):
    i, j, _ = edge
    a, b = sites[i], sites[j]
    normal = cross(a, b)
    return (dot(normal, direction) == 0 and dot(cross(a, direction), normal) > 0
            and dot(cross(direction, b), normal) > 0)


def rational_crossings():
    normals = [cross(sites[i], sites[j]) for i, j, _ in edges]
    points = {}
    for i, j in combinations(range(len(edges)), 2):
        v = cross(normals[i], normals[j])
        g = gcd(*v)
        if not g:
            continue
        v = tuple(c//g for c in v)
        if max(v) <= 0:
            v = tuple(-c for c in v)
        if min(v) < 0 or not inside(edges[i], v) or not inside(edges[j], v):
            continue
        squared = 867*dot(v, v)
        root = isqrt(squared)
        if root*root == squared:
            point = tuple(Fraction(867*c, root) for c in v)
            points.setdefault(point, set()).update((edges[i], edges[j]))
    return points


def row(edge, point):
    i, j, d = edge
    cosine = dot(sites[i], point)/867
    left = (arb(cosine.numerator)/cosine.denominator).acos()
    theta = model["theta"](d)
    z = (model["rho"]*theta).sqrt()
    s = z*left/theta
    t = z-s
    assert s > 0 and t > 0
    c = z*(s.coth()+t.coth())
    r = [arb(0) for _ in sites]
    r[i], r[j] = z/(c.sqrt()*s.sinh()), z/(c.sqrt()*t.sinh())
    return r


def verify_forest(selected):
    labels = list(range(len(sites)))
    for i, j, _ in selected:
        x, y = labels[i], labels[j]
        assert x != y
        labels = [x if k == y else k for k in labels]


def positive_definite(matrix):
    # 仅在每个先行主元严格为正时继续作对称消元。
    a = arb_mat(matrix)
    for j in range(a.nrows()):
        pivot = a[j, j]
        if pivot < 0:
            return False
        assert pivot > 0
        for i in range(j+1, a.nrows()):
            factor = a[i, j]/pivot
            for k in range(i, a.nrows()):
                a[k, i] -= factor*a[k, j]
    return True


def verify():
    points = rational_crossings()
    representatives = {}
    base, extra = [], []
    for point, pair in points.items():
        # 同平面上可能另有弧经过该点，也须逐条检查。
        assert pair == {e for e in edges if inside(e, point)} and len(pair) == 2
        denomin = lcm(*(x.denominator for x in point))
        representatives.setdefault((tuple(sorted(point)), denomin), []).append(point)
        first, second = sorted(pair, key=lambda e: e[2] not in (136, 724))
        assert (first[2], second[2]) in ((136, 172), (724, 372))
        base.append((first, point))
        extra.append((second, point))
    assert len({e for e, _ in base+extra}) == 24 and len(points) == 12
    expected = {(tuple(Fraction(17*c, q) for c in triple), q): 6
                for triple, q in [((341, 541, 661), 531), ((1081, 2111, 2801), 2119)]}
    assert {key: len(orbit) for key, orbit in representatives.items()} == expected
    assert lcm(78597, 531, 2119) == 9826275537
    eig_ticks = {172: 1048455765, 372: 749560610}
    for item in extra:
        group = [*base, item]
        verify_forest([e for e, _ in group])
        matrix = arb_mat([row(e, p) for e, p in group])
        gram = matrix*matrix.transpose()
        eye = arb_mat([[int(i == j) for j in range(13)] for i in range(13)])
        tick = eig_ticks[item[0][2]]
        assert positive_definite(gram-arb(tick)/2**32*eye)
        assert not positive_definite(gram-arb(tick+1)/2**32*eye)
    active = sorted({i for edge, _ in base+extra for i in edge[:2]})
    assert len(active) == 16
    signed_rows = []
    for edge, point in base+extra:
        values = row(edge, point)
        values[edge[1]] = -values[edge[1]]
        signed_rows.append([values[i] for i in active])
    matrix = arb_mat(signed_rows)
    gram = matrix.transpose()*matrix
    eye = arb_mat([[int(i == j) for j in active] for i in active])
    tick = 1513249455
    assert positive_definite(gram-arb(tick)/2**32*eye)
    assert not positive_definite(gram-arb(tick+1)/2**32*eye)
    print("交点轨道的分母和数量", [(k[1],len(v)) for k,v in representatives.items()],
          "任意非空交点集合的单位频率响应下界", arb(min(eig_ticks.values()))/2**32,
          "十二点全部识别时第四个响应特征值下界", arb(tick)/2**32)


if __name__ == "__main__":
    verify()
