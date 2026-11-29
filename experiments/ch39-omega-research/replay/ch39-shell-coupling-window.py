"""在整个正耦合窗认证各实际零点的九层对数质量双差。"""

from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, fmpq, fmpq_mat

model = run_path(str(Path(__file__).with_name("ch39-finite-shell-density-hessian.py")))
degree = 10


def control_matrix():
    collocation = []
    for j in range(degree+1):
        t = fmpq(j, degree)
        collocation.append([comb(degree, k)*t**k*(1-t)**(degree-k) for k in range(degree+1)])
    return arb_mat(fmpq_mat(collocation).inv())


def samples(scale, far, z):
    logs = []
    for j in range(degree+1):
        values = model["density_spectrum"](arb(j)/(100*degree), scale, z, far)
        assert all(1 < v < 16 for v in values[:9])
        assert all(v > 100000 for v in values[9:])
        logs.append(sum(v.log() for v in values[:9])/2)
    return logs


def derivative_controls(values, transform):
    coeff = (transform*arb_mat([[v] for v in values])).entries()
    return [100*degree*(b-a) for a, b in zip(coeff, coeff[1:])]


def derivative_error():
    distance = arb(99)/2
    return 100*80*50/distance**(degree+1)*((degree+1)/distance+1/distance**2)


def calibrated_fermion_cost():
    prior = model["model"]["prior"]
    rg = prior["rg"]
    # 九个低质量的对数之和包括源端质量平移，所有高度取同一外包。
    x = arb("-.018").union(9*arb("4.001").log()+arb(".018"))
    coefficients = [arb(0) for _ in range(3)]
    for index, f in enumerate(prior["fermion"]):
        scalar_exposure = 9*(prior["r"].log()-f)-x
        assert scalar_exposure > 0 and 0 < f < 1
        previous = sum((earlier-f for earlier in prior["fermion"][:index]), arb(0))
        for j, (start, b, d) in enumerate(zip(rg["G0"], rg["beta"], rg["d"])):
            inverse = start-2*(b*(prior["tau"]-f)+d*scalar_exposure+8*previous/3)/rg["loop"]
            assert inverse > 0
            coefficients[j] += d/(8*arb.pi()**2*rg["loop"]*inverse**2)
    cost = 1/sum(coefficients)
    assert arb(56000) < cost < arb(60000)
    return cost


def verify():
    options = [[g for n in range(len(classes)+1) for g in combinations(classes, n)]
               for classes in ((632, 804), (632, 724, 804))]
    data = {(d, g, z): samples(d, g, z) for d, choices in zip((37257, 78597), options)
            for g in choices for z in range(35, 44)}
    transform = control_matrix()
    error = derivative_error()
    rows = {z: [] for z in range(36, 44)}
    for small, large in product(*options):
        def gap(z):
            return [b-a for a, b in zip(data[37257, small, z], data[78597, large, z])]
        source = gap(35)
        # 在每一端 log m 的单调增量小于 .001，源端标定的绝对值始终小于 .002。
        assert abs(source[0]/9) < arb(".001")
        for z in rows:
            values = [b-a for a, b in zip(source, gap(z))]
            slopes = derivative_controls(values, transform)
            enclosure = (min(v.lower() for v in slopes)-error).union(
                max(v.upper() for v in slopes)+error)
            assert not enclosure.contains(0), (small, large, z, enclosure)
            assert not values[0].contains(0) and not values[-1].contains(0)
            crosses = (values[0] > 0) != (values[-1] > 0)
            root = None
            if crosses:
                # 中值定理，使用实际端点读数及整个耦合窗中的导数包围。
                root = -values[0]/enclosure
                assert 0 < root < arb(".01")
            rows[z].append((values[0], values[-1], enclosure, root))
    expected = {36:(32, 0), 37:(32, 0), 38:(0, 0), 39:(20, 20),
                40:(9, 9), 41:(0, 32), 42:(32, 0), 43:(32, 32)}
    for z, records in rows.items():
        roots = [r for _, _, _, r in records if r is not None]
        derivatives = [v for _, _, v, _ in records]
        assert (sum(v > 0 for v in derivatives), len(roots)) == expected[z]
        if z == 41:
            assert all(arb("1.09e-9") < r < arb("3.31e-9") for r in roots)
        if z == 43:
            assert all(arb("4.48e-9") < r < arb("2.19e-8") for r in roots)
        print(z, "正导数、过零数", sum(v > 0 for v in derivatives), len(roots),
              "导数绝对值的外包", min(abs(v).lower() for v in derivatives).str(10),
              max(abs(v).upper() for v in derivatives).str(10),
              "过零耦合的外包", (min(r.lower() for r in roots).str(9),
                                  max(r.upper() for r in roots).str(9)) if roots else None,
              flush=True)

    optimal_couplings, errors = [], []
    for a, b in zip(rows[41], rows[43], strict=True):
        assert a[3] < b[3] and a[2] < 0 < b[2]
        optimum = (a[0]-b[0])/(b[2]-a[2])
        mismatch = (-(a[0]+a[2]*optimum)).intersection(-(b[0]+b[2]*optimum))
        assert optimum > 0 and mismatch > 0
        optimal_couplings.append(optimum)
        errors.append(mismatch)
    assert all(arb("2.55e-9") < x < arb("9.30e-9") for x in optimal_couplings)
    assert all(arb("5.97e-17") < x < arb("9.73e-17") for x in errors)
    print("两个高度的最优耦合范围", min(v.lower() for v in optimal_couplings),
          max(v.upper() for v in optimal_couplings))
    print("每对网格的最小最坏阈值和残差范围",
          min(v.lower() for v in errors), max(v.upper() for v in errors))
    print("只用费米有限项抵消一圈残差所需的最小系数范数外包", calibrated_fermion_cost())


if __name__ == "__main__":
    verify()
