"""在两组分离相位上认证相同的三项静态读数及第四项的严格差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

fiber = run_path(str(Path(__file__).with_name("ch39-global-schur-two-reading-fibers.py")))


def verify():
    _, schur, reference = fiber["equal"]["shell"]()
    functions = fiber["fourier"](schur, reference, sites=(0, 1))
    q = fiber["q"]

    # 固定第一组的第一个角为零，其余三个角以 π 为单位。
    def mismatch(point):
        left, a = fiber["evaluate"](functions, [arb(0), point[0]])
        right, b = fiber["evaluate"](functions, point[1:])
        residual = arb_mat([[u-v] for u, v in zip(left, right)])
        jac = arb_mat([[a[i,1], -b[i,0], -b[i,1]] for i in range(3)])
        return residual, jac

    point = list(map(q, ("1.55411082", "1.55371685", "1.99960293")))
    for _ in range(4):
        residual, jac = mismatch(point)
        step = jac.solve(residual).entries()
        point = [(u-d).mid() for u, d in zip(point, step)]
    radius = q("1e-30")
    box = [u+arb(0,radius) for u in point]
    assert all(0 < u < 2 for u in box)
    residual, jac = mismatch(point)
    _, box_jac = mismatch(box)
    assert box_jac.det() < 0
    inverse = jac.inv()
    shift, derivative = inverse*residual, inverse*box_jac
    for i in range(3):
        bound = sum(abs(int(i == j)-derivative[i,j]) for j in range(3))
        assert abs(shift[i,0])/radius+bound < 1

    def phases(angles):
        return {d:acb(0,arb.pi()*u).exp() for d,u in zip((724,804),angles)}

    left, right = phases((arb(0), box[0])), phases(box[1:])
    gap = (schur(left).inv()[6,6]-schur(right).inv()[6,6]).real
    assert q("6.5864e-8") < gap < q("6.5865e-8")
    print("三读数相同的两组相位角除以 π", [0, box[0].str(18)], [u.str(18) for u in box[1:]])
    print("三个自由角的雅可比行列式与第六站响应之差", box_jac.det().str(15), gap.str(15))
    equal = fiber["equal"]
    tables = equal["spectra"]((left, right))
    roots = equal["root_boxes"](tables, center=("-.250318408", "24.21991221"),
                                iterations=5, resolution=128, rw_text="1e-14", rl_text="4e-13")
    dw, dlog = [b-a for a,b in zip(*roots)]
    dq = 1000*roots[0][1].exp()*dlog.expm1()
    print("右支减左支的分裂参数与能标差 GeV", equal["flow"]["edges"](dw), equal["flow"]["edges"](dq))
    assert q("9.325e-11") < dw < q("9.330e-11") and -22377 < dq < -22323


if __name__ == "__main__":
    verify()
