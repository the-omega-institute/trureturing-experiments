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
    # 固定 βJ=144 的未施加 Gauss 约束的热迹上界。三个群因子逐边分解。
    u1 = 1 + 2/((arb(4)).exp()-1)
    su2 = 1/(1-4*(-arb(108)).exp())
    su3 = 1/(1-128*(-arb(144)).exp())
    matter = 38*comb(19*3*2*2,3)
    partition_bound = arb(2*10**10)
    assert matter*(u1*su2*su3)**135 < partition_bound
    t = 700
    assert partition_bound*(-arb(t-144)/12).exp() < 1
    triangle_weight = 2*2*3*triangles[0]
    assert triangle_weight == 6024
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
        # 携荷 -3 的弱探针逆着背景纯超荷流走一步；另一个方向电能升得更高。
        lines = [Fraction(3,4) + Fraction((d+q)**2-d*d,36) for q in (-3,3)]
        assert lines == [1-Fraction(d,6), 1+Fraction(d,6)]
        assert Fraction(9,20)<lines[0]<Fraction(9,10)<lines[1]
        gap = arb(d*d)/12
        next_gap = {1:arb(1)/3, 2:arb(3)/4, 3:arb(1)}[d]
        lower = arb(triangle_weight)/39*(-t*gap).exp()
        upper_next = 324*partition_bound/38*(-(t-144)*next_gap).exp()
        assert lower > upper_next
        print("次隙吸收线/J、初态能量/J、βJ=700时相邻模型谱权比下界",
              lines[0], Fraction(d*d,12), (lower/upper_next).lower().str(6))
        # 27 个含一软边的面也在吸收窗内。抽出这部分后，余态至少多一条边的费用。
        w_min = 1-arb("1e-17")
        soft_weight = 4*triangles[1]*(2+w_min*w_min)
        soft_shift = gap/3*(1/w_min-1)
        normalization = 1 + partition_bound/38*(-(t-144)*gap).exp()
        ratio = (1 + soft_weight/triangle_weight*(-t*soft_shift).exp())/normalization
        assert ratio > arb("1.05378")
        next_band = 4*gap/3
        t_bound = 2000
        remainder = (324*partition_bound/triangle_weight
                     * (144*next_band - t_bound*(next_band-gap)).exp())
        assert remainder < arb("1e-8")
        print("βJ=700 时相对纯硬三角首项的比例下界", ratio.lower().str(9))


if __name__ == "__main__":
    verify()
