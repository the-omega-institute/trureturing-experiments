"""在每色一粒子的完整站点空间取 Cartan 电荷平方，再压缩到三色轻空间。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

source = Path(__file__).parent
prior = run_path(str(source/"ch39-partial-color-gauss-mixture.py"))
native, charges = prior["native"], prior["charges"]
triples = list(product(range(3), repeat=3))
sectors = [[label for label in triples if sum(label)%3 == k] for k in range(3)]


def blocks(height, green, basis, groups=sectors):
    return blocks_from_modes(normalized_modes(height,basis),green,groups)


def normalized_modes(height,basis):
    frames = []
    for q in charges:
        lap = native["shell"]["laplacian"](q,height)
        modes = native["boundary_embedding"](lap)*basis
        for k in range(3):
            norm = sum(abs(modes[i,k])**2 for i in range(19)).sqrt()
            for i in range(19):
                modes[i,k] /= norm
        frames.append(modes)
    return frames


def blocks_from_modes(frames,green,groups):
    effects = []
    self_energy = []
    for modes in frames:
        pairs = acb_mat([[modes[i,a].conjugate()*modes[i,b]
                          for a,b in product(range(3), repeat=2)] for i in range(19)])
        effects.append(pairs)
        self_energy.append([sum(green[i,i]*pairs[i,k] for i in range(19)) for k in range(9)])
    pair_energy = {(c,d): effects[c].transpose()*green*effects[d]
                   for c in range(3) for d in range(c+1,3)}
    def entry(row, col):
        ids = [3*a+b for a,b in zip(row,col)]
        value = acb(0)
        for c in range(3):
            if all(row[k] == col[k] for k in range(3) if k != c):
                value += self_energy[c][ids[c]]
        for (c,d), pair in pair_energy.items():
            k = 3-c-d
            if row[k] == col[k]:
                value -= pair[ids[c],ids[d]]
        return value*2/3
    return [acb_mat([[entry(a,b) for b in sector] for a in sector]) for sector in groups]


def verify():
    ctx.prec = 160
    shell = native["shell"]
    _, rotation = run_path(str(source/"ch39-cyclic-two-characters-nine.py"))["characters"](shell["geo"]["sites"])
    run_path(str(source/"ch39-eleven-weak-eight-sites.py"))["check_cyclic_geometry"](shell,rotation)
    edges = {frozenset((i,j)) for i,j,_,_ in shell["geo"]["edges"]}
    assert all(frozenset((i,j)) in edges for i in native["INTERIOR"] for j in native["BOUNDARY"])
    assert min(sum(i in pair for pair in edges) for i in native["INTERIOR"]) >= 10
    green = acb_mat(prior["green_matrix"]())
    z = acb(-arb(1)/2,arb(3).sqrt()/2)
    basis = acb_mat([[z**(i*j) for j in range(3)] for i in range(3)])
    identity = acb_mat([[int(i == j) for i in range(9)] for j in range(9)])
    costs = {label:arb(0) for label in triples}
    # 非软化格矩阵的断言留出远大于软边扰动的余量。
    for n in range(2346312,2346345):
        h = acb.zeta_zero(n).imag
        has_low = False
        for sector, matrix in zip(sectors, blocks(h,green,basis)):
            for i,label in enumerate(sector):
                costs[label] += matrix[i,i].real/33
            lower = matrix - arb(".04901")*identity
            upper = matrix - arb(".05499")*identity
            for k in range(1,10):
                def principal(a):
                    return acb_mat([[a[i,j] for j in range(k)] for i in range(k)]).det().real
                assert principal(lower) > 0
                if principal(upper) < 0:
                    has_low = True
        assert has_low
    best = costs.pop((2,1,2))
    assert arb(".07972") < best < arb(".07973")
    assert all(x > arb(".07986") for x in costs.values())
    print("33 枚各自的Cartan 量子能最小本征值均在 (0.049,0.055)，纯字符等权最低者为 (2,1,2)。")


if __name__ == "__main__":
    verify()
