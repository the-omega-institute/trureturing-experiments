"""规范重数不超过六时，共同嵌入两个真实零点传播的最小误差下界。"""
from itertools import product
from pathlib import Path
from runpy import run_path
from flint import acb_mat, arb, ctx

def verify():
    load = run_path(str(Path(__file__).with_name("ch39-two-height-shell-algebra.py")))["load"]
    graph = load("three-ray-chiral-boundary")
    shell = load("shell-weak-extra-states")
    ctx.prec = 256

    sites = graph["geo"]["sites"]
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    sizes = [1 if i == j else 3 for i, j in enumerate(rotation)
             if i == min(i, j, rotation[j])]
    assert sorted(sizes) == [1] + [3]*6
    scale = [arb(s).sqrt() for s in sizes]
    indices = list(product(range(7), repeat=2))

    def gram(number):
        block = shell["sector_matrices"](graph, number)[1][0]
        h = acb_mat([[block[i,j]*scale[i]/scale[j] for j in range(7)]
                     for i in range(7)])
        commutator = acb_mat([
            [(h[i,k] if j == l else 0) - (h[l,j] if i == k else 0)
             for k, l in indices]
            for i, j in indices
        ])
        return commutator.conjugate().transpose()*commutator

    weight = arb(12)/25
    scalar_projector = acb_mat([
        [arb(1)/7 if i == j and k == l else 0 for k, l in indices]
        for i, j in indices
    ])
    lifted = weight*gram(2345698) + (1-weight)*gram(2346228) + scalar_projector

    def negative_pivots(shift):
        matrix = acb_mat(lifted)
        for j in range(49):
            matrix[j,j] -= shift
        count = 0
        for k in range(49):
            pivot = matrix[k,k].real
            assert pivot > 0 or pivot < 0
            count += int(pivot < 0)
            for i in range(k+1, 49):
                for j in range(k+1, i+1):
                    matrix[i,j] -= matrix[i,k]*matrix[j,k].conjugate()/pivot
        return count

    lo, hi = arb("0.00082545908"), arb("0.00082545909")
    assert negative_pivots(lo) == 0 and negative_pivots(hi) == 1
    assert lo/14 > arb("0.00005896136")
    assert (lo/14).sqrt() > arb("0.00767863")
    print("无迹交换子谱隙夹逼、两轨道残差和一阶矩精确时的二阶矩残差下界",lo.str(12),hi.str(12),(lo/14).sqrt().str(12),(lo/14).str(12))


if __name__=="__main__":
    verify()
