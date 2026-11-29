"""用两对网格、两枚目标零点检验共用的有限阈值系数。"""

from functools import cache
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


@cache
def log_masses(scale, zero, far):
    values = prior["spectrum"](scale, zero, far)
    return [v.log()/2 for v in values[:10]]


def field_readings(masses, shift, prefix):
    assert masses[8]+shift < prior["r"].log() < masses[9]+shift
    active = masses[:9]
    pure = prior["gauge_integral"](active, shift)
    yukawa, _ = flow["run_grid"](active, shift, prefix)
    scalar, fermion = threshold_readings(active, shift)
    return pure+yukawa, scalar, fermion


def matching_rows(small, large, zeros, prefix, large_readings, mass_spectrum=log_masses,
                  *, factor_fermion=False):
    normalization = 32*arb.pi()**3
    for z in (35, *zeros):
        a, b = mass_spectrum(37257, z, small), mass_spectrum(78597, z, large)
        gap = sum(b[:9])-sum(a[:9])
        if z == 35:
            source_gap = gap
            shift = source_gap/9
        ra, sa, fa = field_readings(a, shift, prefix)
        if (large, z) not in large_readings:
            large_readings[large, z] = field_readings(b, arb(0), prefix)
        rb, sb, fb = large_readings[large, z]
        scalar_diff = [x-y for x, y in zip(sa, sb)]
        if z == 35:
            source_running = ra-rb
            source_scalar = scalar_diff
            continue
        drift = gap-source_gap
        residual = ra-rb-source_running-drift/(2*arb.pi())
        scalar = [(x-y)/normalization for x, y in zip(scalar_diff, source_scalar)]
        # 两个费米阈值均在九层开启后，源高度的两壳规范轨道在此精确重合。
        fermion = []
        for j, d in enumerate(rg["d"]):
            inverse_gap = 2*d*drift/rg["loop"]
            for left, right in zip(fa, fb):
                assert (right[j]-left[j]-inverse_gap).contains(0)
            factor = (2*d/rg["loop"])*sum(1/(left[j]*right[j]) for left, right in zip(fa, fb))/normalization
            fermion.append(factor)
        if factor_fermion:
            yield scalar, drift, fermion, residual
        else:
            yield [*scalar, *(drift*v for v in fermion), residual]


def verify():
    slopes = [2*b/rg["loop"] for b in rg["beta"]]
    prefix, _ = flow["advance"](flow["initial"](), flow["prefix_time"], rg["G0"], slopes)
    scale = 10**12
    rows = []
    for small, large in [((632, 804), ()), ((), (632, 724, 804))]:
        for row in matching_rows(small, large, (36, 37), prefix, {}):
            rows.append([scale*v for v in row])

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
