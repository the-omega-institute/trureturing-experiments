"""在每对固定网格上，用七枚相邻实际零点检验六个自由的有限匹配系数。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

model = run_path(str(Path(__file__).with_name("ch39-nine-yukawa-finite-matching.py")))


def verify():
    flow, rg = model["flow"], model["rg"]
    slopes = [2*b/rg["loop"] for b in rg["beta"]]
    prefix, _ = flow["advance"](flow["initial"](), flow["prefix_time"], rg["G0"], slopes)
    options = [[group for n in range(len(classes)+1) for group in combinations(classes, n)]
               for classes in ((632, 804), (632, 724, 804))]
    large_readings = {}
    radii, seventh = [], []
    for small, large in product(*options):
        raw = model["matching_rows"](small, large, range(36, 43), prefix, large_readings)
        rows = [[v*k for v, k in zip(row, [10**12]*3+[10**22]*3+[10**12])] for row in raw]
        cofactors = [(-1)**i*arb_mat([r[:6] for k, r in enumerate(rows) if k != i]).det()
                     for i in range(7)]
        det = arb_mat(rows).det()
        assert not det.contains(0) and not cofactors[6].contains(0), (small, large, det, cofactors[6])
        radius = abs(det)/(10**12*sum(abs(w) for w in cofactors))
        last = det/(10**12*cofactors[6])
        radii.append(radius)
        seventh.append(last)
        if not small and not large:
            assert arb("1.031e-12") < radius < arb("1.033e-12")
            assert arb("-9.36e-12") < last < arb("-9.34e-12")
            print("两壳均取近侧时的最优最坏残差与拟合前六行后的第七行", radius, last)
    assert len(radii) == len(seventh) == 32
    assert all(arb("1.29e-14") < x < arb("1.24e-12") for x in radii)
    assert all(arb("2.05e-13") < abs(x) < arb("1.64e-10") for x in seventh)
    assert sum(x < 0 for x in seventh) == 28
    print("各对网格最优最坏残差的外包", min(x.lower() for x in radii), max(x.upper() for x in radii))
    print("第七行绝对残差外包及负值数", min(abs(x).lower() for x in seventh),
          max(abs(x).upper() for x in seventh), sum(x < 0 for x in seventh))


if __name__ == "__main__":
    verify()
