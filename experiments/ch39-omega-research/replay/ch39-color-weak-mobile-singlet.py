"""色弱双规范链的同站四体单态、单边四步跃迁与完整低带隙。"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from runpy import run_path


def singlet_component():
    # 两个夸克的自旋、弱指标分别缩成单态，余下夸克取自旋向上，
    # 与无自旋探针缩成弱单态。对三个夸克的联合自旋-弱标号对称化。
    state = Counter()
    for a, b, c in permutations(range(3)):
        for spin, weak, last_weak in product(range(2), repeat=3):
            spins = [0] * 3
            spins[a], spins[b] = spin, 1-spin
            charges = [0] * 4
            charges[a], charges[b] = weak, 1-weak
            charges[c], charges[3] = last_weak, 1-last_weak
            state[tuple(spins), tuple(charges)] += (-1)**(spin+weak+last_weak)
    return state


def hopping_coefficient():
    state = singlet_component()
    norm = sum(v*v for v in state.values())
    assert norm > 0
    color, weak = Q(4, 3), Q(3, 4)
    middle = {}
    for left, right in combinations(range(4), 2):
        swap_overlap = 0
        for (spin, charges), value in state.items():
            swapped = list(charges)
            swapped[left], swapped[right] = swapped[right], swapped[left]
            swap_overlap += value*state[spin, tuple(swapped)]
        triplet = Q(norm + swap_overlap, 2*norm)
        assert triplet == Q(1, 2)
        middle[left, right] = (1-triplet)/color + triplet/(color+2)
    endpoint = [color+weak]*3 + [weak]
    coefficient = sum(middle[tuple(sorted((a,b)))] / (endpoint[a]*endpoint[d])
                      for a,b,c,d in permutations(range(4)))
    assert coefficient == Q(17136, 3125)
    return coefficient


def verify():
    chapter = Path(__file__).with_name("ch39-moving-local-gauss-baryon.py")
    base = run_path(str(chapter))
    base["verify"]()
    shell = base["shell"]
    sites = shell["geo"]["sites"]
    edges = {(i,j) for i,j,_,_ in shell["geo"]["edges"]}
    rotation = [sites.index((y,z,x)) for x,y,z in sites]
    degrees = [sum(i in edge for edge in edges) for i in range(len(sites))]
    pairs = {edge for edge in edges if max(edge) < 6}
    assert pairs == {(0,2),(1,3),(4,5)}
    assert {tuple(sorted((rotation[i],rotation[j]))) for i,j in pairs} == pairs
    assert all(rotation[i] != i for i in range(6))
    assert max(degrees) == 18
    # 三条软辐边只减小度十站和极点的加权度。
    pole = shell["soft"]["pole"]
    assert degrees[pole] == 18 and set(shell["soft"]["star"]["orbit"]) == {0,3,4}
    weights = list(product((-1,1), repeat=2))
    cube = Counter((sum(x for x,_ in triple), sum(y for _,y in triple))
                   for triple in combinations_with_replacement(weights, 3))
    singlets = {s: sum(cube[s,-h] - cube[s,2-h] for h in (-1,1))
                for s in (-3,-1,1,3)}
    assert singlets == {-3:0, -1:1, 1:1, 3:0}
    assert len(sites)*sum(singlets.values()) == 38

    hop = hopping_coefficient()
    eps, inverse_gap = Q(1,10**10), Q(4,3)
    coupling_sq, perturbation = 72, 186
    remainder = coupling_sq*inverse_gap**4*perturbation**3*eps/(1-inverse_gap*perturbation*eps)
    assert remainder < Q(15,100)
    diagonal = coupling_sq*inverse_gap*eps * sum((inverse_gap*perturbation*eps)**n for n in range(3))
    assert diagonal < Q(1,1000)
    slope = 1+coupling_sq*inverse_gap**2*eps**2*(1+2*inverse_gap*perturbation*eps)
    assert slope < Q(1001,1000)
    assert 18*hop < 99
    # 低六站和外站只在四阶相连。外站消元误差以 τ⁴ 为单位。
    assert 5*slope + remainder + Q(99**2,12)*eps**3 < hop
    print("19 个零通量位置各含一个自旋二重态，四步跃迁系数为", hop)
    print("同强电项、同动能、零磁项下，第七与第六能级之差大于 10 τ⁴/J³。")


if __name__ == "__main__":
    verify()
