"""在两组分离相位上认证相同的三项静态读数及其他端口的严格差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

fiber = run_path(str(Path(__file__).with_name("ch39-global-schur-two-reading-fibers.py")))


def root_box(mismatch, seed):
    q = fiber["q"]
    point = list(map(q, seed))
    n = len(point)
    for _ in range(6):
        residual, jac = mismatch(point)
        step = jac.solve(residual).entries()
        point = [(u-d).mid() for u, d in zip(point, step)]
    radius = q("1e-30")
    box = [u+arb(0,radius) for u in point]
    assert all(0 < u < 2 for u in box)
    residual, jac = mismatch(point)
    _, box_jac = mismatch(box)
    assert not box_jac.det().contains(0)
    inverse = jac.inv()
    shift, derivative = inverse*residual, inverse*box_jac
    for i in range(n):
        bound = sum(abs(int(i == j)-derivative[i,j]) for j in range(n))
        assert abs(shift[i,0])/radius+bound < 1
    return box, box_jac.det()


def phases(angles):
    return {d:acb(0,arb.pi()*u).exp() for d,u in zip((724,804),angles)}


def scale_difference(left, right, center):
    equal = fiber["equal"]
    tables = equal["spectra"]((left, right))
    roots = equal["root_boxes"](tables, center=center,
                                iterations=5, resolution=128, rw_text="1e-14", rl_text="4e-13")
    dw, dlog = [b-a for a,b in zip(*roots)]
    dq = 1000*roots[0][1].exp()*dlog.expm1()
    print("右支减左支的分裂参数与能标差 GeV", equal["flow"]["edges"](dw), equal["flow"]["edges"](dq))
    return dw, dq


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

    box, det = root_box(mismatch, ("1.55411082", "1.55371685", "1.99960293"))
    left, right = phases((arb(0), box[0])), phases(box[1:])
    gap = (schur(left).inv()[6,6]-schur(right).inv()[6,6]).real
    assert q("6.5864e-8") < gap < q("6.5865e-8")
    print("三读数相同的两组相位角除以 π", [0, box[0].str(18)], [u.str(18) for u in box[1:]])
    print("三个自由角的雅可比行列式与第六站响应之差", det.str(15), gap.str(15))
    dw, dq = scale_difference(left, right, ("-.250318408", "24.21991221"))
    assert q("9.325e-11") < dw < q("9.330e-11") and -22377 < dq < -22323


def two_pair_box(functions, seed):
    def mismatch(point):
        left, a = fiber["evaluate"](functions, point[:2])
        right, b = fiber["evaluate"](functions, point[2:])
        residual = arb_mat([[u-v] for u,v in zip(left,right)])
        jac = arb_mat([[a[i,0],a[i,1],-b[i,0],-b[i,1]] for i in range(4)])
        return residual, jac
    return root_box(mismatch, seed)


def verify_two_ports():
    _, schur, ref = fiber["equal"]["shell"]()
    functions = fiber["fourier"](schur, ref, sites=(0,1), pairs=((0,1),))
    box, det = two_pair_box(functions, (".2612363", "1.0709829", "1.0702816", ".2621334"))
    assert box[0] < box[2]
    print("行列式、两个同站和站间强度均相同", [v.str(16) for v in box], det.str(12))
    dw, dq = scale_difference(phases(box[:2]), phases(box[2:]), ("-.25026725", "24.2189555"))
    assert fiber["q"]("9.274e-10") < dw < fiber["q"]("9.275e-10")
    assert -125885 < dq < -125831


def verify_all_sites():
    model, schur, ref = fiber["equal"]["shell"]()
    q = fiber["q"]
    sites = model["sites"]
    orbits = []
    for i in (0, 1, 6):
        site = sites[i]
        orbits.append({sites.index(site[k:]+site[:k]) for k in range(3)})
    assert orbits == [{0,3,4}, {1,2,5}, {6,7,8}]
    assert all(i < 6 <= j < 9 for i,j,d,_ in model["edges"] if d in (724,804))
    functions = fiber["fourier"](schur, ref, sites=(0,1,6))

    box, det = two_pair_box(functions, (".002664", ".446718", "1.552891", "1.996945"))
    assert box[0] < box[2]
    left, right = phases(box[:2]), phases(box[2:])
    transmission = abs(schur(left).inv()[0,1])**2-abs(schur(right).inv()[0,1])**2
    assert q(".00120952") < transmission < q(".00120953")
    print("九个同站响应及行列式相同的两组相位角除以 π", [u.str(18) for u in box])
    print("四阶雅可比行列式与两站传输强度之差", det.str(15), transmission.str(15))
    dw, dq = scale_difference(left, right, ("-.250316654", "24.21987904"))
    assert q("9.005e-11") < dw < q("9.010e-11") and -21873 < dq < -21819


if __name__ == "__main__":
    verify()
    verify_all_sites()
    verify_two_ports()
