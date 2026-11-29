"""让壳上同站密度势参与标量层的质量匹配，在八个实际零点检验七个响应方向。"""

from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_mat

root = Path(__file__).resolve().parent
model = run_path(str(root / "ch39-nine-yukawa-finite-matching.py"))
normalized_stiffness = run_path(str(root / "ch39-refined-nine-thresholds.py"))["normalized_stiffness"]


@cache
def portal_log_mass(scale, zero, far):
    stiffness = normalized_stiffness(scale, zero, far)
    n = stiffness.nrows()
    eye = acb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    eigenvalues = stiffness.eig(multiple=True)
    assert all(v.imag.contains(0) for v in eigenvalues)
    assert sum(1 < v.real < 16 for v in eigenvalues) == 9
    assert sum(v.real > 100000 for v in eigenvalues) == n-9
    cov = (stiffness+4*eye).inv()
    projector = (eye+stiffness/1000).inv()
    for _ in range(4):
        low = projector*projector
        complement = eye-projector
        projector = low*(low+complement*complement).inv()
    log_derivative = projector*stiffness.inv()
    area = sum(log_derivative[i, i].real*cov[i, i].real for i in range(n))/2
    # 阶数十六的滤波误差，含 1/2 以及协方差范数的 1/5 上界。
    error = n*arb(".016")**16/10
    return area+arb(0, error.upper())


def verify():
    flow, rg = model["flow"], model["rg"]
    prefix, _ = flow["advance"](flow["initial"](), flow["prefix_time"], rg["G0"],
                                [2*b/rg["loop"] for b in rg["beta"]])
    options = [[g for n in range(len(classes)+1) for g in combinations(classes, n)]
               for classes in ((632, 804), (632, 724, 804))]
    large_readings = {}
    radii, final_values = [], []
    for small, large in product(*options):
        source = portal_log_mass(37257, 35, small)-portal_log_mass(78597, 35, large)
        rows = []
        for z, raw in zip(range(36, 44), model["matching_rows"](small, large, range(36, 44),
                                                                prefix, large_readings), strict=True):
            portal = (portal_log_mass(37257, z, small)-portal_log_mass(78597, z, large)-source)/(2*arb.pi())
            rows.append([v*k for v, k in zip(raw[:6], [10**12]*3+[10**22]*3)]
                        + [10**9*portal, 10**12*raw[-1]])
        cofactors = [(-1)**(i+7)*arb_mat([r[:7] for k, r in enumerate(rows) if k != i]).det()
                     for i in range(8)]
        det = arb_mat(rows).det()
        assert not det.contains(0) and not cofactors[7].contains(0), (small, large, det)
        radii.append(abs(det)/(10**12*sum(abs(w) for w in cofactors)))
        final_values.append(det/(10**12*cofactors[7]))
        if not small and not large:
            assert arb("4.64e-13") < radii[-1] < arb("4.66e-13")
            assert arb("-3.47e-12") < final_values[-1] < arb("-3.45e-12")
            print("两壳均取近侧时的八行最优误差和第八行预报残差", radii[-1], final_values[-1], flush=True)
    assert len(radii) == 32
    assert all(arb("5.14e-15") < x < arb("5.61e-13") for x in radii)
    assert all(arb("4.34e-14") < abs(x) < arb("4.18e-12") for x in final_values)
    assert sum(x < 0 for x in final_values) == 20
    print("各对网格最优最坏残差的外包", min(x.lower() for x in radii), max(x.upper() for x in radii))
    print("第八行绝对残差外包及负值数", min(abs(x).lower() for x in final_values),
          max(abs(x).upper() for x in final_values), sum(x < 0 for x in final_values))


if __name__ == "__main__":
    verify()
