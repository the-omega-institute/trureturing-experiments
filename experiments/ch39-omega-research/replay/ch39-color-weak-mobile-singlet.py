"""色弱双规范链的同站四体单态、单边四步跃迁与完整低带隙。"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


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


def hopping_coefficient(charge_unit_energy):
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
        electric = color + 4*charge_unit_energy
        middle[left, right] = (1-triplet)/electric + triplet/(electric+2)
    endpoint = [color+weak+charge_unit_energy]*3 + [weak+9*charge_unit_energy]
    coefficient = sum(middle[tuple(sorted((a,b)))] / (endpoint[a]*endpoint[d])
                      for a,b,c,d in permutations(range(4)))
    return coefficient


def verify():
    chapter = Path(__file__).with_name("ch39-moving-local-gauss-baryon.py")
    base = run_path(str(chapter))
    base["verify"]()
    shell = base["shell"]
    with ctx.workprec(180):
        low,high = (acb.zeta_zero(n).imag for n in (2346312,2346344))
        offset = shell["soft"]["point"]["study"]["offset"]
        loss_low,loss_high = [arb(23)/(25*2**20)/(h*h+offset) for h in (low,high)]
        distortion = (loss_low-loss_high)/(1-loss_low)
        assert arb("1.25141515e-23") < distortion < arb("1.25141516e-23")
        print("跨整段零点高度的电导比减一", distortion)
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

    hop = hopping_coefficient(Q(0))
    charged_hop = hopping_coefficient(Q(1,36))
    assert hop == Q(17136,3125) and charged_hop == Q(598752,145483)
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
    assert Q(79,20)*slope + remainder + Q(99**2,12)*eps**3 < charged_hop
    # 三条硬边上的纯超荷环达到三个较小商的带外阈值。
    boundary = (6,7,8)
    assert set(combinations(boundary,2)) <= edges and pole not in boundary
    for order in (1,2,3,6):
        # 中心生成元 (ω₃,−1,exp(iπ/3)) 在两种物质表示上平凡。
        assert all((2*triality + 3*parity + charge) % order == 0
                   for triality,parity,charge in ((1,1,1),(0,1,-3)))
    # 核对低 Casimir 表。缺席的 p+q≥2、二倍弱自旋≥2 或 |n|>6
    # 单独已超过最大全商候选最小电能 1。
    edge_types = []
    for (p,q), spin, n in product(((0,0),(1,0),(0,1)), range(2), range(-6,7)):
        if (p,q,spin,n) == (0,0,0,0):
            continue
        color = Q(p*p+q*q+p*q+3*(p+q),3)
        energy = color + Q(spin*(spin+2),4) + Q(n*n,36)
        character = (2*(p-q)+3*spin+n) % 6
        edge_types.append((character,energy))
    quotient_gap = min(e for char,e in edge_types if char == 0)
    assert quotient_gap == 1
    gaps = []
    for order in (1,2,3):
        extra_edge = min(e for char,e in edge_types if char and char % order == 0)
        assert extra_edge == Q(order*order,36)
        gaps.append(min(quotient_gap, 3*extra_edge))
    gaps.append(quotient_gap)
    assert gaps == [Q(1,12), Q(1,3), Q(3,4), Q(1)]
    print("四种全局规范群的纯电隙（以 J 为单位）", gaps)
    print("量子超荷下的四步系数为", charged_hop, "第七与第六能级之差大于 7.9 τ⁴/J³。")
    print("19 个零通量位置各含一个自旋二重态，四步跃迁系数为", hop)
    print("同强电项、同动能、零磁项下，第七与第六能级之差大于 10 τ⁴/J³。")


if __name__ == "__main__":
    verify()
