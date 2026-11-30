"""只给三个轻内站添加共同非负二次质量，检验实际高度的曲率。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

mass = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-mass.py")))
ward = mass["ward"]
inner = [i for i, p in enumerate(ward["shell"]["sites"]) if sorted(p) == [13,13,23]]
assert inner == [6,7,8]


def response(height, q):
    h, first, second = ward["clock_kernel_and_derivatives"](height, q)
    # 固定高度的归一常数；dt 与 dtt 只对分子中的核求导。
    scale = h.det().real
    assert scale > 0
    values = [[], [], []]
    for mu in range(4):
        shifted = acb_mat(h)
        for i in inner:
            shifted[i,i] += mu
        determinant = shifted.det()/scale
        green = shifted.inv()
        x = green*first
        slope = x.trace()
        log_second = (green*second-x*x).trace()
        for column, z in zip(values, (determinant, determinant*slope,
                                      determinant*(log_second+slope*slope))):
            assert z.imag.contains(0)
            column.append(z.real)
    # μ³ 系数为删去三个内站的主子式，由于所有带钟边碰到内站而与高度无关。
    d = mass["interpolate"](values[0])
    dt, dtt = (mass["interpolate"](v[:3]) for v in values[1:])
    assert dt(arb(3)).overlaps(values[1][3]) and dtt(arb(3)).overlaps(values[2][3])
    assert d.degree() == 3 and all(c > 0 for c in d.coeffs())
    return d*dtt-dt**2, d**2


def table(h):
    height = acb.zeta_zero(h).imag
    return mass["weighted_sum"]({q: response(height,q) for q in ward["charges"]})


def verify():
    ctx.prec = 256
    shell = ward["shell"]
    clock_edges = [(i,j) for i,j,d,_ in shell["edges"] if d in (724,804)]
    assert len(clock_edges) == 12 and all(i in inner or j in inner for i,j in clock_edges)
    rows = {h:table(h) for h in ward["heights"]}
    base = rows[36]
    assert all(v > 0 for v in base[0].coeffs())
    calibration = mass["compare"](rows[3539], base, arb(1))
    signs = [v > 0 for v in calibration.coeffs()]
    assert calibration.degree() == 59 and mass["variations"](calibration) == 1
    assert signs == [False]*59 + [True]
    left, right = map(arb, ("8312.43649727486","8312.43649727488"))
    assert calibration(left) < 0 < calibration(right)
    box = left.union(right)
    reference = mass["at_interval"](base, box)
    assert arb("3.94691215e-5") < reference < arb("3.94691217e-5")
    print("3539 唯一配平质量与第36枚参考曲率", box.str(18,more=True), reference.str(14))
    rates = ward["returns"]["expected_ratios"]
    limits, calibrated = {}, {}
    for h, pair in rows.items():
        rate = arb(rates[h][1], arb(".000001"))**2 if h in rates else arb(1)
        numerator = rate*pair[0]*base[1]
        denominator = pair[1]*base[0]
        assert numerator.degree() == denominator.degree() == 59
        assert all(c > 0 for c in denominator.coeffs())
        limits[h] = numerator[59]/denominator[59]
        calibrated[h] = rate*mass["at_interval"](pair,box)/reference
        if h == 5457:
            ratios = [a/b for a,b in zip(numerator.coeffs(), denominator.coeffs())]
            assert ratios[0] > 0 and all(a < b for a,b in zip(ratios,ratios[1:]))
        print(h, "3539定标时平方比及无穷质量极限",
              calibrated[h].str(11,more=True), limits[h].str(11,more=True))
    assert arb(".7771439") < calibrated[5457] < arb(".7771475")
    error = 1-limits[5457]
    assert arb(".1852151") < error < arb(".1852189")
    assert all(abs(value-1) < error for h,value in limits.items() if h != 5457)
    print("全十一处固定36归一最坏误差的下确界",error.str(13,more=True))
    outer = [i for i,site in enumerate(shell["sites"]) if sorted(site)==[1,5,29]]
    assert len(outer) == 6 and all(shell["V"][i] == -6 for i in outer)
    assert all(shell["V"][i] == -10 for i in inner)
    # 内外站的裸站点势相等，给出与谱力数据独立的约定 μ=4。
    intrinsic_mass = shell["V"][outer[0]]-shell["V"][inner[0]]
    assert intrinsic_mass == 4
    reference = mass["curvature"](base,intrinsic_mass)
    geo3539 = mass["curvature"](rows[3539],intrinsic_mass)/reference
    geo5457 = arb(rates[5457][1],arb(".000001"))**2*mass["curvature"](rows[5457],intrinsic_mass)/reference
    assert arb(".56367759") < geo3539 < arb(".56367761")
    assert arb(".5334766") < geo5457 < arb(".5334792")
    print("μ=4，第3539及5457枚平方比",geo3539.str(12),geo5457.str(12,more=True))


if __name__ == "__main__":
    verify()
