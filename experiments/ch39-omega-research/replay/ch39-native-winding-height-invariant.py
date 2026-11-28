"""用实际零点的正凸组合消去全部钟边谐波，限制跨高度固定的两站制备。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx

source = run_path(str(Path(__file__).with_name("ch39-native-winding-preparation.py")))
graph = source["graph"]
FREQUENCIES = (1, 2, 3, 4, 6, 8, 12)
INDICES = (1, 2, 4, 5, 6, 7, 8, 10, 11, 13, 15, 16, 18, 20, 21, 22, 23, 24,
           25, 26, 27, 28, 33, 34, 35, 36, 37, 40, 44)
# 在前 43 个高度上同号的线性泛函，不取常数项。
SEPARATOR = (-31734, 21126, -24541, -90780, 130661, -131631, 141977, -95125,
             95261, -123860, -167619, 50079, -59595, -150086, -76405, 45906,
             54453, 23794, -48836, -25648, -13528, -64741, -17798, 63154,
             78214, -57854, 18181, -152942)


def clock_column(index):
    phases = graph["geo"]["phases"](acb.zeta_zero(index).imag)
    column = [arb(1)]
    for chord in (724, 804):
        for q in FREQUENCIES:
            z = phases[chord]**q
            column.extend((z.real, z.imag))
    return column


def six_charge_static_sign():
    height = acb.zeta_zero(1).imag
    diff = source["step"](12, height)-source["step"](6, height)
    geo = graph["geo"]
    pole = graph["soft"]["pole"]
    sites = geo["sites"]
    magnitudes = []
    for i, j, chord, _ in geo["edges"]:
        if chord in (724, 804):
            continue
        value = diff[i, j].real
        if pole in (i, j) or geo["det"](sites[pole], sites[i], sites[j]) == 0:
            # 静态相位为实单位数，两种偶荷读数精确相等。
            assert value.contains(0)
        else:
            assert value < 0
            magnitudes.append(-value)
    maximum = max(magnitudes)
    assert arb(".01007894") < maximum < arb(".010079")
    print("静态边荷六差的最大绝对值", maximum.str(15))


def frobenius_upper(matrix):
    return sum(abs(z).upper()**2 for z in matrix.entries()).sqrt().upper()


def neutral_preparations():
    uniform = acb_mat([[arb(1)/19 for _ in range(19)] for _ in range(19)])
    for n in source["order"]["HEIGHTS"]:
        h = acb.zeta_zero(n).imag
        neutral = source["step"](0, h)
        diff = source["step"](2, h)-source["step"](1, h)
        power = neutral
        for _ in range(1, 40):
            assert (diff*power).trace().real > arb(".0012")
            power = power*neutral
        limiting = (diff*uniform).trace().real
        floor = limiting-frobenius_upper(diff)*frobenius_upper(power-uniform)
        assert floor > arb(".0023")
        print("中性制备编号及 40 步起未归一化迹差下界", n, floor.lower().str(12))


def verify():
    columns = {index: clock_column(index) for index in range(1, 45)}
    weights = arb_mat([columns[n] for n in INDICES]).transpose().solve(
        arb_mat([[1]]+[[0] for _ in SEPARATOR]))
    assert len(INDICES) == len(SEPARATOR)+1
    assert all(w > arb(".000375") for w in weights.entries())
    assert sum(weights.entries()).contains(1)
    for index in range(1, 44):
        separation = sum(c*v for c, v in zip(SEPARATOR, columns[index][1:]))
        assert separation > 9996
    print("两个钟的全部谐波首次可同时消去的前缀", max(INDICES),
          "正权支撑数", len(INDICES), "最小权", min(weights.entries()).str(14))
    source["coherent_pairs"]()
    six_charge_static_sign()
    neutral_preparations()


if __name__ == "__main__":
    ctx.prec = 256
    verify()
