"""纯电四体模型中额外中心扇区最先出现的分站物质态。"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    soft = shell["soft"]
    pole = soft["pole"]
    spokes = {tuple(sorted((pole, i))) for i in soft["star"]["orbit"]}
    edges = {(i,j) for i,j,_,_ in geo["edges"]}
    hard = edges-spokes
    assert len(hard) == 132 and spokes == {(0,14), (3,14), (4,14)}
    neighbours = [set() for _ in geo["sites"]]
    for i, j in hard:
        neighbours[i].add(j)
        neighbours[j].add(i)
    common = [len(neighbours[i] & neighbours[j]) for i,j in hard]
    triangles = Counter()
    for vertices in combinations(range(19),3):
        face = set(combinations(vertices,2))
        if face <= edges:
            triangles[len(face & spokes)] += 1
    assert triangles == {0:502, 1:27} and sum(common) == 3*triangles[0]
    for index in (2346312,2346344):
        height = acb.zeta_zero(index).imag
        loss = arb(23)/25 * arb(2)**-20 / (height**2 + soft["point"]["study"]["offset"])
        assert 0 < loss < arb("1e-17")
    for d, expected in ((1,(1,5,33300)), (2,(1,9,6024)), (3,(0,18,6024))):
        # k^2>18 已超过三组的候选值。k=3 的零余流属于全商；
        # 非零余流至少占三条边，每条整数荷的绝对值至少为 d。
        costs = {}
        for k in range(-4,5):
            if (k-3)%d == 0:
                rest = 3*d*d if k==3 else 2*d*abs(3-k)
                costs[k] = k*k + rest
        best = min(costs.values())
        choices = [k for k, cost in costs.items() if cost==best]
        paths = (3-expected[0])//d
        multiplicity = 4*sum(comb(n,paths) for n in common)
        assert (choices,best,multiplicity) == ([expected[0]],expected[1],expected[2])
        energy = Fraction(3,4) + Fraction(best,36)
        assert energy < 1 + Fraction(d*d,12)
        print("中心子群阶数、额外分站态最低电能/J、重数、低温首项系数",
              d, energy, multiplicity, Fraction(multiplicity,38))


if __name__ == "__main__":
    verify()
