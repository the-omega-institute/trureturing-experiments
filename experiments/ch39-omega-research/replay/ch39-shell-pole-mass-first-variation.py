"""二点空间格上最低可见极点的对数质量右导数与跨高度标定差。"""

from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

common = run_path(str(Path(__file__).with_name("ch39-shell-common-pole-scale.py")))
previous = common["previous"]


def first_variation(scale, zero, grid):
    a, _ = previous["model"]["density_kernel"](scale, zero, grid)
    roots = previous["model"]["density_spectrum"](arb(0), scale, zero, grid)
    size = a.nrows()
    approx, basis = a.eig(right=True, algorithm="approx")
    basis = basis.mid()
    inverse = basis.inv()
    diagonal = acb_mat(size, size)
    for i, value in enumerate(approx):
        diagonal[i, i] = value.real.mid()
    first = min(range(size), key=lambda i: float(diagonal[i, i].real))
    assert min(roots) > 1 and all(diagonal[i, i].real > 1 for i in range(size))

    # 非正规近似矩阵的预解式由其实际相似基的条件数控制。
    def frobenius(matrix):
        return sum(v.abs_upper()**2 for v in matrix.entries()).sqrt().upper()

    residual = frobenius(a*basis-basis*diagonal)
    condition = frobenius(basis)*frobenius(inverse)
    matrix_error = residual*frobenius(inverse)*condition
    # 对 (A+4+t)^(-1/2) 使用正实轴的预解式积分。
    assert matrix_error < arb("1e-25")
    v = acb_mat([[basis[i, first]] for i in range(size)])
    norm_squared = sum(abs(x)**2 for x in v.entries())
    norm = norm_squared.sqrt().lower()
    angle = frobenius(a*v-roots[0]*v)/(norm*(roots[1]-roots[0]))
    assert angle < arb("1e-25")
    weights = [abs(v[i, 0])**2/norm_squared for i in range(size)]
    row = [sum(weights[i]*basis[i, j]*inverse[j, i] for i in range(size))
           for j in range(size)]
    answer = sum(comb(3, k)*sum(row[j]/(diagonal[j, j].real+4+4*k).sqrt()
                                for j in range(size)) for k in range(4))/8
    assert answer.imag.contains(0) or abs(answer.imag) < arb("1e-25")
    error = matrix_error/(2*arb(5).sqrt()**3)+2*angle/arb(5).sqrt()
    return (answer.real+arb(0, error.upper()))/(4*roots[0]), roots[0]


def verify():
    values = {(d, g, z): first_variation(d, z, g)
              for d, grids in zip((37257, 78597), previous["options"])
              for g, z in product(grids, common["heights"])}
    signs = []
    for z in range(36, 44):
        slopes = []
        products = []
        for s, b in product(*previous["options"]):
            def gap(h):
                sr, sa = values[37257, s, h]
                br, ba = values[78597, b, h]
                return (ba/sa).log()/2, br-sr
            g0, s0 = gap(35)
            g1, s1 = gap(z)
            slopes.append(s1-s0)
            products.append((g1-g0)*(s1-s0))
        assert all(not v.contains(0) for v in products)
        signs.append(sum(v < 0 for v in products))
        print(z, "向标定值靠近的网格对数与双差初始斜率范围", signs[-1],
              min(v.lower() for v in slopes).str(8), max(v.upper() for v in slopes).str(8), flush=True)
    assert signs == [9, 11, 2, 2, 6, 6, 8, 13]
    print("八高度、32对网格中的靠近总数", sum(signs))


if __name__ == "__main__":
    verify()
