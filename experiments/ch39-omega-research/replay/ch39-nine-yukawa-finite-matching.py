"""用两对网格、两枚目标零点检验共用的有限阈值系数。"""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

flow = run_path(str(Path(__file__).with_name("ch39-nine-yukawa-grid-flow.py")))
prior = flow["prior"]
rg = prior["rg"]


def threshold_readings(masses, shift):
    segments = list(prior["gauge_segments"](masses, shift))
    sums = [arb(0) for _ in range(3)]
    fermion_inverses = []
    for current, following in zip(segments, segments[1:]):
        end = current[3]
        if following[4] == current[4]+1:
            assert following[5] == current[5]
            sums = [s+1/g for s, g in zip(sums, end)]
        else:
            assert current[4] == following[4] == 9 and following[5] == current[5]+1
            fermion_inverses.append(end)
    assert len(fermion_inverses) == 2 and segments[-1][4:] == (9, 2)
    return sums, fermion_inverses


def verify():
    slopes = [2*b/rg["loop"] for b in rg["beta"]]
    prefix, _ = flow["advance"](flow["initial"](), flow["prefix_time"], rg["G0"], slopes)
    scale = 10**12
    normalization = 32*arb.pi()**3
    rows = []
    for small, large in [((632, 804), ()), ((), (632, 724, 804))]:
        data = {}
        gaps = {}
        for z in (35, 36, 37):
            a, b = [[v.log()/2 for v in prior["spectrum"](d, z, far)[:10]]
                    for d, far in [(37257, small), (78597, large)]]
            data[z] = a, b
            gaps[z] = sum(b[:9])-sum(a[:9])
        shift = gaps[35]/9
        raw = {}
        for z, (a, b) in data.items():
            assert a[8]+shift < prior["r"].log() < a[9]+shift
            assert b[8] < prior["r"].log() < b[9]
            ga = prior["gauge_integral"](a[:9], shift)
            gb = prior["gauge_integral"](b[:9], arb(0))
            ya, _ = flow["run_grid"](a[:9], shift, prefix)
            yb, _ = flow["run_grid"](b[:9], arb(0), prefix)
            sa, fa = threshold_readings(a[:9], shift)
            sb, fb = threshold_readings(b[:9], arb(0))
            raw[z] = ga-gb+ya-yb, [x-y for x, y in zip(sa, sb)], fa, fb
        for z in (36, 37):
            drift = gaps[z]-gaps[35]
            running, scalar, fa, fb = raw[z]
            residual = running-raw[35][0]-drift/(2*arb.pi())
            scalar = [(x-y)/normalization for x, y in zip(scalar, raw[35][1])]
            # 两个费米阈值均在九层开启后，源高度的两壳规范轨道在此精确重合。
            fermion = []
            for j, d in enumerate(rg["d"]):
                inverse_gap = 2*d*drift/rg["loop"]
                for a, b in zip(fa, fb):
                    assert (b[j]-a[j]-inverse_gap).contains(0)
                fermion.append(inverse_gap*sum(1/(a[j]*b[j]) for a, b in zip(fa, fb))/normalization)
            rows.append([scale*v for v in (*scalar, *fermion, residual)])

    # 四行的带符号三阶余子式给出消去三个标量系数的精确线性组合。
    cofactors = [(-1)**i*arb_mat([r[:3] for k, r in enumerate(rows) if k != i]).det()
                 for i in range(4)]
    def project(column):
        return sum(w*r[column] for w, r in zip(cofactors, rows))
    pure = abs(project(6))
    assert pure > 0
    cost = sum(abs(project(j)) for j in (3, 4, 5))
    total_weight = sum(abs(w) for w in cofactors)
    assert cost.upper() > 0
    required = pure.lower()/cost.upper()
    residual_floor = (pure-1000*cost)/(scale*total_weight)
    assert arb(".000241") < pure < arb(".000242")
    assert required > arb("1.89e9")
    assert residual_floor > arb("3.25e-13")
    print("标量三列与残差的缩放行列式绝对值", pure,
          "费米系数最大绝对值的必要下界", required,
          "费米系数均不超过 1000 时的最坏残差下界", residual_floor)


if __name__ == "__main__":
    verify()
