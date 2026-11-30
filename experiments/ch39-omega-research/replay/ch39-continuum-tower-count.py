"""用原连续弧的轻谱检验两圈匹配窗内目标塔的整数重数。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import acb, arb

arc = run_path(str(Path(__file__).with_name("ch39-continuum-arc-two-loop.py")))
equal = arc["equal"]
flow = equal["flow"]
q, pi = equal["q"], flow["pi"]
wbox = flow["hull"]("-.251", "-.249")
length = flow["hull"]("24.15", "24.27")
shifts = flow["mass_shifts"](wbox, omit_down=True)


def difference_upper(light, high):
    beta = flow["sm"]["BETA"]
    if not light:
        b = [-v/(2*pi) for v in beta]
        B = [[-v/(8*pi**2) for v in row] for row in flow["sm"]["B"]]
        end = equal["taylor"]["advance"](flow["source"][:], length, b, B, 32)
        return (end[0]-end[1]).upper()
    corr = flow["evolve"]((light, high), wbox, length, False, 512,
                          heavy_span=6, closed=(3,))
    difference = flow["source"][0]-flow["source"][1]+corr[0]-corr[1]
    difference -= (beta[0]-beta[1])*length/(2*pi)
    for (b, _), shift in zip(flow["species"], shifts):
        if shift is not None:
            difference += (b[0]-b[1])*(sum(light)+len(light)*shift)/(2*pi)
    return difference.upper()


def large_counts(towers):
    # 相对匹配点的时间从 −6 到 0。逐阈值向后取整构造逐分量的上解。
    resolution = 2048
    events = defaultdict(list)
    for j, shift in enumerate(shifts):
        if shift is None:
            continue
        for tower, copies in towers:
            for value in tower:
                tick = int(((value+shift)*resolution).upper().ceil().unique_fmpz())
                assert -6*resolution < tick < 0
                events[tick].append((j, copies))

    beta = [-b/(2*pi) for b in flow["sm"]["BETA"]]
    matrix = [[-v/(8*pi**2) for v in row] for row in flow["sm"]["B"]]
    before = equal["taylor"]["advance"](flow["source"][:], length-6, beta, matrix, 32)
    upper = [v.upper() for v in before]
    dt = arb(1)/resolution
    for tick in range(-6*resolution, 0):
        for j, copies in events.get(tick, ()):
            b, B = flow["species"][j]
            for i in range(3):
                beta[i] -= copies*b[i]/(2*pi)
                for k in range(3):
                    matrix[i][k] -= copies*B[i][k]/(8*pi**2)

        # 在正解上弱行的其它两圈项均非正。积分 x' ≤ −c−d/x。
        c, d = -beta[1], -matrix[1][1]
        if c > 0 and d > 0 and all(x <= 0 for x in matrix[1]):
            x = upper[1]
            lifetime = x/c-d/(c*c)*(1+c*x/d).log()
            if lifetime+q(".005") < -tick*dt:
                return (-tick*dt-lifetime).lower()

        # 从上端向量出发，验证一步比较流的管道，并向上舍入。
        tube = [v+arb(0, 64*dt) for v in upper]
        assert all(v > 0 for v in tube)
        inverse = [1/v for v in tube]
        rates = [b+flow["dot"](row, inverse) for b, row in zip(beta, matrix)]
        assert all(abs(v) < 64 for v in rates)
        upper = [(v+dt*r).upper() for v, r in zip(upper, rates)]
    raise AssertionError("正流终止证书未闭合")


def verify():
    model, _, _ = equal["shell"]()
    def logs(height):
        phases = model["phases"](acb.zeta_zero(height).imag)
        return [v.log()/2-arb(32).log() for v in arc["light_levels"](model, phases)]
    reference = logs(35)
    high = arb(200000).log()/2-arb(32).log()
    for height in range(36, 44):
        target = logs(height)
        bound = max(difference_upper(reference+n*target, high) for n in range(12))
        margin = large_counts(((reference, 1), (target, 13)))
        print(height, "至多十一座的超荷减弱上界", float(bound),
              "至少十三座的正流时间缺口下界", float(margin), flush=True)
        assert bound < q("-.069") and margin > q(".005")


if __name__ == "__main__":
    verify()
