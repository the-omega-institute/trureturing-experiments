"""在所有含对角点的完整非负整壳中隔离十九点壳的归一最短弦。"""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

lattice = run_path(str(Path(__file__).with_name("ch39-nineteen-lattice-shells.py")))


def shortest_above_floor(u):
    radius_squared = 3*u*u
    points = lattice["shell"](radius_squared)
    assert len(points) >= u
    if len(points) < 2:
        return None
    minimum = 4*radius_squared
    for p, q in combinations(points, 2):
        minimum = min(minimum, lattice["square_distance"](p, q))
        if 100*minimum < radius_squared:
            return None
    return Fraction(minimum, radius_squared)


def verify():
    ctx.prec = 112
    # 经纬角各分 23 格，同格两点弦距不超过参数矩形的欧氏直径。
    bins = 23
    assert arb(2).sqrt()*arb.pi()/(2*bins) < arb(1)/10
    observations = []
    for u in range(1, bins*bins+1, 2):
        value = shortest_above_floor(u)
        if value is not None:
            observations.append((value, u))
    observations.sort()
    target = Fraction(4, 289)
    index = observations.index((target, 17))
    neighbors = observations[index-1:index+2]
    assert neighbors == [(Fraction(8, 675), 15), (target, 17), (Fraction(24, 1681), 41)]
    assert Fraction(1, 100) < neighbors[0][0]
    print("归一平方最短弦至少为 1/100 的全部奇对角参数及读数", observations)
    angles = [2*((arb(q.numerator)/q.denominator).sqrt()/2).asin()
              for q, _ in neighbors]
    assert angles[0] < arb(7)/60 < angles[1] < arb(19)/160 < angles[2]
    print("两侧最近邻壳与原壳的最短中心角", *(value.str(14) for value in angles))


if __name__ == "__main__":
    verify()
