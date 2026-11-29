"""用整数坐标逐层枚举两条原大圆短弧，计算归一化单步平方弦长的锐界。"""

from fractions import Fraction
from math import gcd, isqrt

START = (1, 5, 29)
TARGETS = ((13, 23, 13), (23, 13, 13))
SQUARED_RADIUS = 867


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0])


def arc_points(scale, target):
    normal = cross(START, target)
    normal = tuple(x // gcd(*normal) for x in normal)
    left, right = cross(normal, START), cross(target, normal)
    nx, ny, nz = normal
    squared_radius = SQUARED_RADIUS * scale**2
    coefficient = ny**2 + nz**2
    points = set()
    for x in range(isqrt(squared_radius) + 1):
        # L = ny*y + nz*z, w = -nz*y + ny*z.
        linear = -nx * x
        discriminant = coefficient * (squared_radius - x*x) - linear**2
        if discriminant < 0:
            continue
        root = isqrt(discriminant)
        if root**2 != discriminant:
            continue
        for w in {root, -root}:
            y, rem_y = divmod(ny * linear - nz * w, coefficient)
            z, rem_z = divmod(nz * linear + ny * w, coefficient)
            point = (x, y, z)
            if rem_y or rem_z or min(point) < 0:
                continue
            if dot(left, point) >= 0 and dot(right, point) >= 0:
                points.add(point)
    ordered = sorted(points, key=lambda p: -dot(START, p))
    assert ordered[0] == tuple(scale * x for x in START)
    assert ordered[-1] == tuple(scale * x for x in target)
    return ordered


def chord_cost(u, v, scale):
    return Fraction(sum((a - b)**2 for a, b in zip(u, v)), scale**2)


def verify():
    records = []
    for scale in range(1, 440):
        arcs = [arc_points(scale, t) for t in TARGETS]
        threshold = max(chord_cost(p, q, scale)
                        for arc in arcs for p, q in zip(arc, arc[1:]))
        if not records or threshold < records[-1][1]:
            records.append((scale, threshold))
    assert records == [(1, 804), (313, 724), (439, Fraction(64800, 439))]

    for points, best_any, best_one in zip(arcs, (57800, 64800), (114996, 128316)):
        assert len(points) == 4
        costs = [chord_cost(a, b, 439) for a, b in zip(points, points[1:])]
        assert max(costs) == Fraction(best_any, 439)
        for midpoint in points[1:-1]:
            assert max(chord_cost(points[0], midpoint, 439),
                       chord_cost(midpoint, points[-1], 439)) == Fraction(best_one, 439)
    print("两弧共同的严格改善点", [(d, str(c)) for d, c in records])
    print("439 倍壳上每弧最多一个中继的精确共同门槛", Fraction(128316, 439))


if __name__ == "__main__":
    verify()
