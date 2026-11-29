"""全量子色弱超荷链中，六态内的轨道展宽与七阶系数。"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb

parent = run_path(str(Path(__file__).with_name("ch39-color-weak-mobile-singlet.py")))


def verify():
    shell = run_path(str(Path(__file__).with_name("ch39-moving-local-gauss-baryon.py")))["shell"]
    edges = {(i,j) for i,j,_,_ in shell["geo"]["edges"]}
    pole = shell["soft"]["pole"]
    tuned = shell["soft"]["star"]["orbit"]
    degree = [sum(i in e for e in edges) for i in range(19)]
    for i,j in combinations(tuned,2):
        assert tuple(sorted((i,j))) not in edges
        neighbors = [k for k in range(19)
                     if tuple(sorted((i,k))) in edges and tuple(sorted((j,k))) in edges]
        assert pole in neighbors and degree[pole] == 18
        assert Counter(degree[k] for k in neighbors if k != pole) == {16:2,18:3}
    hop = parent["hopping_coefficient"](Q(1,36))
    # 两个共轭字符与平凡字符之间的七阶能差。包住整个高度带的 δ。
    delta = arb(0, "6e-19")
    bridges = (3/(4*(8+delta)) + 2/(4*(6+delta)) + (1-delta)**14/(4*(8-2*delta)))
    coefficient = 3*arb(hop.numerator)**2/hop.denominator**2 * bridges
    assert arb("10.58642866490") < coefficient < arb("10.58642866491")
    eps = Q(1,10**10)
    # 全商中纯电隙至少为 1，八步及更高阶的直接跨对余量。
    direct = 72*186**6*eps/(1-186*eps)
    bandwidth = 2*(2*direct + Q(100**2,12))
    assert bandwidth < 1200000
    assert 1200000*eps**3/Q(79,10) < Q(152,10**27)
    print("三个软站任意一对有六个共同邻站，七阶能差系数", coefficient)
    print("0<τ/J≤10⁻¹⁰ 的全域上，六态带宽与其上方谱隙之比小于 1.52×10⁻²⁵。")


if __name__ == "__main__":
    verify()
