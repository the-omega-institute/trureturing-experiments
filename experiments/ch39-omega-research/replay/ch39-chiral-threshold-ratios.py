"""未知上下型汤川倍率下，三种删桥手征质量处方的阈值比和最近间距。"""
from fractions import Fraction
from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx

root = Path(__file__).resolve().parent
graph = run_path(str(root/"ch39-three-ray-chiral-boundary.py"))
three = run_path(str(root/"ch39-three-height-heavy-dirac-trace.py"))


def threshold_curves(numbers):
    heights, boundary, *_ = three["three_height_weights"](graph, numbers)
    keep = [i for i in range(19) if i not in boundary]

    def block(matrix):
        return acb_mat([[matrix[i,j] for j in keep] for i in keep])

    rows = [[[], []] for _ in range(3)]
    for h in heights:
        left = graph["laplacian"](1, h)
        assert left.det().real > 0
        full, inherited = block(left.inv()), block(left).inv()
        for flavor, q in enumerate((4, -2)):
            right = graph["laplacian"](q, h)
            assert right.det().real > 0
            gram = block(right*right)
            for row, matrix in zip(rows, (full*gram, inherited*gram, gram)):
                eig = matrix.eig(algorithm="rump")
                assert all(z.imag.contains(0) for z in eig)
                levels = sorted((z.real for z in eig), key=lambda x: float(x.mid()))
                assert levels[0] > 0 and all(a < b for a,b in pairwise(levels))
                row[flavor].append(levels[0])
    curves = []
    for up, down in rows:
        switches = [d/u for u, d in zip(up, down)]
        order = sorted(range(3), key=lambda i: float(switches[i].mid()))
        assert all(switches[i] < switches[j] for i, j in pairwise(order))
        vertices = []
        for j in order:
            values = [down[i] if i == j or switches[i] < switches[j] else switches[j]*up[i]
                      for i in range(3)]
            vertices.append((values[1]/values[0], values[2]/values[0]))
        curves.append(vertices)
    return curves


def rational_vertices(curves):
    scale = 10**12
    result = []
    for curve in curves:
        points = []
        for vertex in curve:
            coords = []
            for val in vertex:
                numerator = (scale*val).mid().floor().unique_fmpz()
                assert abs(val-arb(numerator)/scale) < arb(2)/scale
                coords.append(Fraction(int(numerator), scale))
            points.append(tuple(coords))
        result.append(points)
    return result


def segment_distance(left, right):
    # L∞ 距离的对偶单位球为菱形。以垂直于两段的直线细分后，
    # 投影间隔在菱形每条边上分段仿射，最大值必在端点或分割点。
    directions = [(1, 0), (0, 1)]
    for (x, y), (xx, yy) in (left, right):
        directions.append((y-yy, xx-x))
    best = Fraction(0)
    for dx, dy in directions:
        norm = abs(dx)+abs(dy)
        if norm:
            a = [dx*x+dy*y for x, y in left]
            b = [dx*x+dy*y for x, y in right]
            best = max(best, (min(a)-max(b))/norm, (min(b)-max(a))/norm)
    return best


def verify():
    ctx.prec = 320
    minima = {-1: (".01167917143", ".01167917146"),
              0: (".01369208074", ".01369208076"),
              1: (".00565946413", ".00565946416")}
    for shift in (-1, 0, 1):
        numbers = tuple(n+shift for n in three["NUMBERS"])
        curves = rational_vertices(threshold_curves(numbers))
        gaps = [min(segment_distance(i, j) for i in pairwise(a) for j in pairwise(b))
                for a, b in combinations(curves, 2)]
        error = Fraction(4, 10**12)
        lo, hi = map(Fraction, minima[shift])
        assert lo < min(gaps)-error and min(gaps)+error < hi
        print("编号位移与三对阈值轨迹的最大坐标范数距离", shift,
              [float(x) for x in gaps], "逐项误差至多 4e-12")


if __name__ == "__main__":
    verify()
