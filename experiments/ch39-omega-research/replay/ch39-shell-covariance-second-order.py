"""同站正密度作用的完整 S 协方差在零耦合处的二阶系数。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

prior = run_path(str(Path(__file__).with_name("ch39-shell-joint-holdouts.py")))
model = prior["model"]


def second_order(scale, zero, far):
    a, density = model["density_kernel"](scale, zero, far)
    size = a.nrows()
    shifted = acb_mat(a)
    for i in range(size):
        shifted[i, i] += 4
    c, g = shifted.inv(), a.inv()
    h = [[abs(c[i, j])**2 for j in range(size)] for i in range(size)]
    k = acb_mat([[h[i][j]*g[i, j] for j in range(size)] for i in range(size)])
    for i in range(size):
        assert density[i] > 0 and c[i, i].real.overlaps(density[i])
        k[i, i] += sum(h[i][j]*g[j, j].real for j in range(size))
    return k


def verify():
    largest = []
    for scale, grids in zip((37257, 78597), prior["options"]):
        for far, zero in product(grids, range(35, 44)):
            k = second_order(scale, zero, far)
            largest.append(max(k[i, j].abs_lower() for i in range(k.nrows()) for j in range(i)))
    assert len(largest) == 108 and min(largest) > arb("4.9e-5")
    print("108个核各自最大非对角二阶系数的共同下界", min(largest))


if __name__ == "__main__":
    verify()
