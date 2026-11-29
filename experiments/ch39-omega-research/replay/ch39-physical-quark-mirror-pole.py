"""第 11431 枚真实零点，极点两项同单位顶角的物理三十五阶行列式。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


def adj(matrix):
    return matrix.conjugate().transpose()


def identity(size):
    return acb_mat([[int(i == j) for j in range(size)] for i in range(size)])


def verify():
    model = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    stiffness, scale, radius = model["verify"]()
    ctx.prec = 224
    unit = scale / (radius * stiffness.sqrt())
    height = acb.zeta_zero(11431).imag
    interior = [i for i in range(19) if i not in model["boundary_sites"]()]
    pole = model["soft"]["pole"]
    momentum = arb(16)
    print("动量 GeV", (momentum*unit).str(12), "极点编号", pole)
    assert arb("1.33038e14") < momentum*unit < arb("1.33040e14")

    def rows(charge):
        lap = model["laplacian"](charge, height)
        return acb_mat([[lap[i, j] for j in range(19)] for i in interior])

    def kernel_weight(block):
        projection = identity(19) - adj(block)*(block*adj(block)).solve(block)
        return projection[pole, pole].real

    left = rows(1)
    for charge in (4, -2):
        right = stiffness*rows(charge)
        bare = acb_mat(35, 35)
        for j in range(16):
            for i in range(19):
                bare[i, 19+j] = left[j, i].conjugate()
                bare[19+j, i] = right[j, i]
        mirror_site = 19 + interior.index(pole)
        sites = (pole, mirror_site)
        # 一阶欧氏算子的逆，仅压缩到两个手征顶角所在的四维子空间。
        rl = (momentum**2*identity(35) + bare*adj(bare)).inv()
        rr = (momentum**2*identity(35) + adj(bare)*bare).inv()
        cross = rl*bare
        w = acb_mat(4, 4)
        for i, si in enumerate(sites):
            for j, sj in enumerate(sites):
                w[i,j] = cross[si,sj]
                w[i,j+2] = momentum*rl[si,sj]
                w[i+2,j] = -momentum*rr[si,sj]
                w[i+2,j+2] = cross[sj,si].conjugate()
        quadratic = w.det().real
        w2 = w*w
        linear = ((sum(w[i,i] for i in range(4))**2 - sum(w2[i,i] for i in range(4)))/2).real
        light = kernel_weight(left)*kernel_weight(right)/momentum**2
        quartic = linear**2 - 2*quadratic - light**2
        assert light > 0 and linear > 0 and quadratic > 0
        upper_quartic = arb("-4.08e-9") if charge == 4 else arb("-3.07e-9")
        assert quartic < upper_quartic
        # f=log(1+A h+B h²) 的三阶导数由 2 f' 与 (A+2B h)²-3B(1+A h+B h²) 定号。
        upper_slope = linear + 600*quadratic
        lower_gap = 3*quadratic - upper_slope**2
        upper_value = 1 + 300*linear + 300**2*quadratic
        third_lower = 4*linear*lower_gap / upper_value**3
        assert lower_gap > 0 and third_lower > arb("3.7e-13")
        print("荷", charge, "四次余量", quartic.str(14),
              "h 从 0 到 300 的势三阶导数下界", third_lower.lower().str(10))



if __name__ == "__main__":
    verify()
