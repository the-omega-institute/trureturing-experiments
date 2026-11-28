"""同一原壳传播下，经典起点概率和实两站相干制备对五场质量源的区别。"""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx

order = run_path(str(Path(__file__).with_name("ch39-native-winding-heat-order.py")))
graph = order["graph"]
INDEX = 2346228
CHARGES = (1, 4, 2, 3, 6)
DIRECTION = ((-1, 2), (1, 3), (-1, 3), (1, 2), (2, 1))
CLOCK_EDGES = ((0, 7), (0, 8), (0, 16), (1, 6), (6, 7))
STATIC_EDGES = ((0, 10), (0, 16), (6, 7), (9, 13), (9, 15))


def step(charge, height):
    identity = acb_mat([[int(i == j) for j in range(19)] for i in range(19)])
    return identity-graph["laplacian"](charge, height)/36


def classical_starts():
    outer = sorted(set(permutations((1, 5, 29))))
    assert graph["geo"]["sites"][:6] == outer
    for index in order["HEIGHTS"]:
        h = acb.zeta_zero(index).imag
        one, two = (step(q, h) for q in (1, 2))
        cube = two**3-one**3
        delta = sum(cube[i, i].real for i in range(6))/6
        if index != INDEX:
            assert delta < 0
            print("六外站等权三步差", index, delta.str(12))
            continue
        # 前 61 步直接逐站取幂。自第 62 步起只需荷二最大本征值的局域谱权。
        power_one, power_two = one**2, two**2
        for _ in range(3, 62):
            power_one, power_two = power_one*one, power_two*two
            assert all(power_two[i, i].real > power_one[i, i].real for i in range(19))
        maximum_one = max(v.real for v in one.eig())
        levels, vectors = two.eig(right=True)
        j = max(range(19), key=lambda k: float(levels[k].real.mid()))
        maximum_two = levels[j].real
        assert all(maximum_two > v.real for k, v in enumerate(levels) if k != j)
        norm_weights = [abs(vectors[i, j])**2 for i in range(19)]
        minimum_weight = min(norm_weights)/sum(norm_weights)
        assert maximum_two > maximum_one > 0
        assert minimum_weight*(maximum_two/maximum_one)**62 > 1
        print("两荷最大一步本征值与荷二最小站点谱权",
              *(x.str(12) for x in (maximum_one, maximum_two, minimum_weight)))


def coherent_pairs():
    h = acb.zeta_zero(INDEX).imag
    # 对实密度矩阵，改变电荷符号相当于共轭，不改变实读数。
    differences = [step(2*q, h)-step(q, h) for q in CHARGES]
    target = arb_mat([[arb(num)/den] for num, den in DIRECTION])
    for static_only, basis, lo, hi in (
            (False, CLOCK_EDGES, ".00640975925", ".00640975927"),
            (True, STATIC_EDGES, ".000000143194776", ".000000143194778")):
        edges = [(i, j) for i, j, d, _ in graph["geo"]["edges"]
                 if not static_only or d not in (724, 804)]
        assert all(edge in edges for edge in basis)
        columns = arb_mat([[diff[i, j].real for i, j in edges] for diff in differences])
        selected = arb_mat([[diff[i, j].real for i, j in basis] for diff in differences])
        rates = selected.solve(target)
        norm = sum(abs(w) for w in rates.entries())
        signs = []
        for w in rates.entries():
            assert w > 0 or w < 0
            signs.append([1 if w > 0 else -1])
        dual = selected.transpose().solve(arb_mat(signs))
        dual_norm = max(abs(v).upper() for v in (columns.transpose()*dual).entries())
        pairing = (target.transpose()*dual)[0, 0]
        assert pairing > 0 and dual_norm > 0
        lower, upper = 1/norm, dual_norm/pairing
        assert arb(lo) < lower and upper < arb(hi)
        print("限静态边、达到倍率、对偶上界", static_only, lower.str(14), upper.str(14))


if __name__ == "__main__":
    ctx.prec = 256
    classical_starts()
    coherent_pairs()
