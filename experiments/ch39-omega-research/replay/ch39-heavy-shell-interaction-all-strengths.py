"""十个重站任意径向不减相互作用在全强度下对真实高度曲率的影响。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))


def block(matrix, rows, columns):
    return acb_mat([[matrix[i,j] for j in columns] for i in rows])


def row_norm(matrix):
    return max(sum(abs(x) for x in row).upper() for row in matrix.tolist())


def response(h, q):
    matrices = ward["clock_kernel_and_derivatives"](h,q)
    light, heavy = range(9), range(9,19)
    a,a1,a2 = [block(m,light,light) for m in matrices]
    b,b1,b2 = [block(m,light,heavy) for m in matrices]
    d,d1,d2 = [block(m,heavy,heavy) for m in matrices]
    adj = lambda m: m.conjugate().transpose()
    g = a.inv()
    g1 = -g*a1*g
    g2 = 2*g*a1*g*a1*g - g*a2*g
    schur = d - adj(b)*g*b
    derivative = d1 - adj(b1)*g*b - adj(b)*g1*b - adj(b)*g*b1
    second = (d2 - adj(b2)*g*b - adj(b)*g*b2 - adj(b)*g2*b
              - 2*(adj(b1)*g*b1+adj(b1)*g1*b+adj(b)*g1*b1))
    floor = min((schur[i,i].real-sum(abs(schur[i,j]) for j in range(10) if i != j)).lower()
                for i in range(10))
    assert floor > 0
    alpha, beta = row_norm(derivative)/floor, row_norm(second)/floor
    bare = ward["trace_real"](g*a2-g*a1*g*a1)
    return bare, alpha.upper(), beta.upper()


def verify():
    dimension = 10*sum(ward["multiplicities"])
    assert dimension == 150
    bounds = {}
    for index in (36,3539,5457):
        height = acb.zeta_zero(index).imag
        rows = [response(height,q) for q in ward["charges"]]
        center = sum(n*row[0] for n,row in zip(ward["multiplicities"],rows))
        alpha, beta = (max(row[k] for row in rows) for k in (1,2))
        low = center-dimension*beta-dimension*(dimension+1)*alpha**2
        high = center+dimension*beta
        bounds[index] = low.union(high)
        print("零点、轻块曲率、重场一二阶相对导数界、全势类真实曲率",
              index,center.str(13),alpha.str(6),beta.str(6),low.str(10),high.str(10))

    assert arb("131.56") < bounds[36] < arb("144.31")
    assert arb("-35.33") < bounds[3539] < arb("-25.34")
    assert arb("2.04") < bounds[5457] < arb("7.47")
    assert bounds[3539]/bounds[36] < arb("-.1755")


if __name__ == "__main__":
    verify()
