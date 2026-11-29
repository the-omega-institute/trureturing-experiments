"""任意十九站复 Higgs 剖面的顶底质量要求多大的共同局部耦合。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx
import numpy as np


local = run_path(str(Path(__file__).with_name("ch39-unmarked-site-chord-response.py")))
adjoint = local["adjoint"]


def maps(height):
    q, u, d = [local["light_basis"](height, charge)[1] for charge in (1,4,-2)]
    def compressed(right):
        return acb_mat([[q[s,i].conjugate()*right[s,j] for s in range(19)]
                        for i in range(3) for j in range(3)])
    return compressed(u).conjugate(), compressed(d)


def witness(matrix):
    scale = 2**36
    def rounded(x):
        return acb(arb(int(round(x.real*scale)))/scale, arb(int(round(x.imag*scale)))/scale)
    return acb_mat([[rounded(v) for v in row] for row in matrix])


def numeric(matrix):
    return np.array([[complex(matrix[i,j]) for j in range(matrix.ncols())] for i in range(matrix.nrows())])


def norm_certificate(matrix):
    mid = numeric(matrix)
    _, vectors = np.linalg.eigh(mid @ mid.conj().T)
    # 用近似左奇异向量作固定的二进有理换基，余差由球区间重新核验。
    basis = witness(vectors.conj().T)
    change = basis*adjoint(basis)
    def row_radius(a, j):
        return sum((abs(a[j,k]).upper() for k in range(a.ncols()) if k != j), arb(0))
    low = min((change[j,j].real.lower()-row_radius(change,j)).lower() for j in range(change.nrows()))
    assert low > arb("0.99")
    transformed = basis*matrix
    gram = transformed*adjoint(transformed)
    high = max((gram[j,j].real.upper()+row_radius(gram,j)).upper() for j in range(gram.nrows()))
    return (high/low).sqrt().upper()


def verify():
    ctx.prec = 192
    floors = ("18.2655", "33.8845", "33.0441", "60.4017", "21.9313", "15.5594")
    for index, floor in zip(local["native"]["ZEROS"], floors, strict=True):
        center = acb.zeta_zero(index).imag
        up, down = maps(center)
        fit = witness(numeric(up) @ np.linalg.pinv(numeric(down)))
        slope = norm_certificate(fit)
        parts = 32
        radius = arb(1)/(200*parts)
        error = arb(0)
        for j in range(parts):
            up, down = maps(center+(2*j+1-parts)*radius + arb(0,radius))
            error = max(error, norm_certificate(up-fit*down))
        lower = (arb("0.8573") - arb(3).sqrt()*slope*arb("0.01410"))/error
        assert lower > arb(floor)
        print(index, slope.str(7), error.str(7), lower.lower().str(8), flush=True)


if __name__ == "__main__":
    verify()
