"""纯规范两圈低能分支对质量参数、尺度的灵敏度及真实零点交点。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

crossing = run_path(str(Path(__file__).with_name("ch39-closed-down-two-loop-crossing.py")))
flow = crossing["flow"]
q, hull, dot, pi = flow["q"], flow["hull"], flow["dot"], flow["pi"]
sm = flow["sm"]


def sensitivity(masses, w, length, steps=1024, *, species_light=None, split_down=False):
    phases = []
    flow["evolve"](masses, w, length, False, steps, heavy_span=6, closed=() if split_down else (3,),
                   species_light=species_light, split_down=split_down,
                   observe_heavy=lambda n, g: phases.append((n, g)))
    dt = arb(6)/steps
    earliest = [[arb(0) for _ in range(3)] for _ in range(steps+1)]
    latest = [[arb(0) for _ in range(3)] for _ in range(steps+1)]
    changing = [(1, 5/(1+5*w)), (2, -5/(1-5*w))]
    if split_down:
        changing.append((3, -1/(1-w)-4/(1+4*w)))
    for tag, derivative in changing:
        shift = flow["mass_shifts"](w, omit_down=not split_down)[tag]
        beta, matrix = flow["species"][tag]
        for mass in (masses[0] if species_light is None else species_light[tag]):
            if split_down and tag == 3 and mass+shift > 0:
                continue
            time = (6+mass+shift)/dt
            lo = int(time.lower().floor().unique_fmpz())
            hi = int(time.upper().floor().unique_fmpz())
            assert 0 <= lo <= hi < steps
            gauge = phases[lo][1][:]
            for _, gs in phases[lo+1:hi+1]:
                gauge = [a.union(b) for a, b in zip(gauge, gs)]
            for i in range(3):
                jump = derivative*(beta[i]/(2*pi)+dot(matrix[i], gauge)/(8*pi**2))
                assert jump <= 0 or jump >= 0
                lower_tick, upper_tick = (lo, hi+1) if jump <= 0 else (hi+1, lo)
                earliest[lower_tick][i] += jump.lower()
                latest[upper_tick][i] += jump.upper()
    # 两列的连续部分。尺度导数在固定的首个重段坐标处等于纯轻场速度。
    y = [[arb(0)]*3, [-b/(2*pi)-dot(row, phases[0][1])/(8*pi**2)
                       for b, row in zip(sm["BETA"], sm["B"])]]
    lower, upper = [arb(0)]*3, [arb(0)]*3
    for k, (counts, gauge) in enumerate(phases):
        lower = [a+b for a, b in zip(lower, earliest[k])]
        upper = [a+b for a, b in zip(upper, latest[k])]
        jac = [[(sm["B"][i][j]+sum(n*mat[i][j] for n, (_, mat) in zip(counts, flow["species"])))
                *gauge[j]**2/(8*pi**2) for j in range(3)] for i in range(3)]
        for column, speed in enumerate((300, 10)):
            pad = speed*dt
            tube = [v+arb(0,pad) for v in y[column]]
            if column == 0:
                tube = [v+a.union(b) for v, a, b in zip(tube, lower, upper)]
            rate = [dot(row, tube) for row in jac]
            assert all(abs(v) < speed for v in rate)
            y[column] = [v+dt*d for v, d in zip(y[column], rate)]
    lower = [a+b for a, b in zip(lower, earliest[-1])]
    upper = [a+b for a, b in zip(upper, latest[-1])]
    y[0] = [v+a.union(b) for v, a, b in zip(y[0], lower, upper)]
    return [(a-b, c-b) for a,b,c in y]


def verify():
    centers = [
        (36, "-.249540", "24.20581", ".000100", ".0056", 16384),
        (37, "-.249790", "24.21019", ".000100", ".0056", 16384),
        (38, "-.250068", "24.21521", ".000055", ".0033", 32768),
        (39, "-.249910", "24.21232", ".000060", ".0033", 32768),
        (40, "-.250037", "24.21464", ".000032", ".0022", 65536),
        (41, "-.250118", "24.21615", ".000100", ".0056", 16384),
        (42, "-.249695", "24.20850", ".000100", ".0056", 16384),
        (43, "-.249720", "24.20894", ".000100", ".0056", 16384),
    ]
    for height, w0, l0, rw, rl, steps in centers:
        masses = flow["actual_grids"]([height])
        ctx.prec = 128
        w = hull("-.251", "-.249")
        length = hull("24.15", "24.27")
        derivatives = sensitivity(masses, w, length)
        print(height, "超弱、色弱两差分别关于 w 与对数尺度的导数",
              [[flow["edges"](v) for v in pair] for pair in derivatives], flush=True)
        (a, c), (b, d) = derivatives
        assert a < 0 and c < 0 and b < 0 and d > 0
        w0, l0, rw, rl = map(q, (w0, l0, rw, rl))
        radius = (rw, rl)
        assert abs(w0+q("1/4")) > rw
        assert w.contains(w0+arb(0,rw)) and length.contains(l0+arb(0,rl))
        corr = flow["evolve"](masses, w0, l0, False, steps, heavy_span=6, closed=(3,))
        for i, row in enumerate(crossing["projectors"]):
            value = crossing["projected_residual"](masses, w0, l0, row, corr)
            norm = sum(abs(int(i == j)-row[0]*u-row[2]*v)*radius[j]/radius[i]
                       for j, (u,v) in enumerate(derivatives))
            cost = abs(value)/radius[i]+norm
            print(height, "自映射中心误差与导数上界之和", i, float(cost.upper()), flush=True)
            assert cost < 1


if __name__ == "__main__":
    verify()
