"""实际跨壳配对上，完整复标量阶跃塔的两圈规范运行。"""
from bisect import bisect_right
from itertools import accumulate
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
native = run_path(str(ROOT / "ch39-native-color-masses.py"))
sm = run_path(str(ROOT / "ch39-two-loop-shell-separation.py"))
q = sm["q"]
pi = arb.pi()
source = [4*pi/q(v)**2 for v in (".467453", ".63811", "1.0583")]


def hull(a, b):
    return arb(a).union(arb(b))


def actual_grids(heights):
    ctx.prec = 384
    native["refresh_geometry"]()
    six = native["six"]
    grids = six["grids"](37257, (632, 804)) + six["grids"](78597, (632, 724, 804))
    rows = [[six["spectrum"](size, height, far) for height in (35, *heights)]
            for size, far in grids]
    units = [sum(v.log() for v in row[0][:9])/9 for row in rows]
    # 先扣去逐网格参考单位，再包围八种允许的大网格共同标定。
    unit_range = min(x.lower() for x in units[4:]).union(max(x.upper() for x in units[4:]))
    towers = [[[(v.log()-unit)/2-arb(32).log() for v in row]
               for row in pair] for pair, unit in zip(rows, units)]
    ends = [[tower[0], *(t[h] for t in towers)] for h in range(1, len(heights)+1)
            for tower in towers]
    low = [sorted((v for row in end for v in row[:9]), key=lambda v: v.mid())
           for end in ends]
    assert all(len(row) == 117 for row in low)
    low = [min(x.lower() for x in group).union(max(x.upper() for x in group))+unit_range/2
           for group in zip(*low)]
    high = min(v.lower() for end in ends for row in end for v in row[9:])+unit_range/2
    return low, high


def scalar_terms(color, weak, charge):
    casimir = [q("3/5")*q(charge)**2, q("3/4") if weak == 2 else 0,
               q("4/3") if color == 3 else 0]
    index = [color*weak*c/d for c, d in zip(casimir, (1, 3, 8))]
    beta = [x/3 for x in index]
    matrix = [[index[i]*(4*c + (q("2/3")*(0, 2, 3)[i] if i == j else 0))
               for j, c in enumerate(casimir)] for i in range(3)]
    return beta, matrix


species = [scalar_terms(*r) for r in ((3, 2, "1/6"), (3, 1, "-2/3"), (1, 1, "1"),
                                      (3, 1, "1/3"), (1, 2, "-1/2"))]
assert all((sum(b[i] for b, _ in species)-q("2/3")).contains(0) for i in range(3))


def mass_shifts(w, *, omit_down=False):
    return [arb(0), abs(1+5*w).log(), abs(1-5*w).log(),
            None if omit_down else abs((1-w)/(1+4*w)).log(), arb(0)]


class Thresholds:
    def __init__(self, logs):
        self.bounds = []
        for endpoint in (arb.upper, arb.lower):
            values = sorted(endpoint(x) for x in logs)
            self.bounds.append((values, list(accumulate(values, initial=arb(0)))))

    def read(self, time):
        counts, lengths = [], []
        for (values, sums), t in zip(self.bounds, (time.lower(), time.upper())):
            count = bisect_right(values, t)
            counts.append(count)
            lengths.append(count*t - sums[count])
        return hull(*counts), lengths[0].union(lengths[1])


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


monitor = (115, -333, 218)


def evolve(masses, w, length, yukawa, steps=1024, *, heavy_yukawa_rows=None,
           heavy_span=4, closed=(), heavy_projection=None, observe_heavy=None, species_light=None,
           split_down=False, reset_light_projection=True):
    weights = monitor if heavy_projection is None else heavy_projection
    def rows(matrix):
        return [*matrix, [dot(weights, col) for col in zip(*matrix)]]
    sm_rows, yukawa_rows = rows(sm["B"]), rows(sm["D"])
    scalar_rows = [rows(matrix) for _, matrix in species]
    light, high = masses
    assert not (split_down and 3 in closed)
    shifts = mass_shifts(w, omit_down=3 in closed)
    assert length > heavy_span
    tables = [light]*len(shifts) if species_light is None else species_light
    assert len(tables) == len(shifts)
    for tag, (shift, table) in enumerate(zip(shifts, tables)):
        smallest, largest = min(x.lower() for x in table), max(x.upper() for x in table)
        if shift is None:
            # 负四分之一处只延拓运行方程；物理质量的表示归一在该点奇异。
            reciprocal = abs((1+4*w)/(1-w))
            assert smallest.exp() > reciprocal and high.exp() > reciprocal
        elif split_down and tag == 3:
            assert smallest+shift > -heavy_span and high+shift > 0
        elif tag in closed:
            assert smallest+shift > 0 and high+shift > 0
        else:
            assert smallest+shift > -heavy_span and largest+shift < 0 and high+shift > 0
    grids = [Thresholds(light)]*len(shifts) if species_light is None else [Thresholds(t) for t in tables]
    correction = [arb(0) for _ in range(4)]
    logs = [2*q(x).log() for x in
            ".00000615 .00311 .8616 .0000135 .000268 .01401 .0000028227 .00059465 .010101".split()] if yukawa else []
    zero = [arb(0)]*5
    for heavy in (False, True):
        dt = (arb(heavy_span) if heavy else length-heavy_span)/steps
        if heavy and heavy_yukawa_rows is not None:
            logs = []
        for k in range(steps):
            z = hull(k, k+1)*dt
            if heavy:
                z -= heavy_span
                time = length+z
                counts, exposure = zip(*((0, 0) if s is None else g.read(z-s) for s,g in zip(shifts,grids)))
            else:
                time = z
                counts = exposure = zero
            gauge = []
            xpad, ypad = 10*dt.upper(), q("1/2")*dt.upper()
            for i in range(3):
                cost = sm["BETA"][i]*time + sum(b[i]*e for (b, _), e in zip(species, exposure))
                inverse = source[i]-cost/(2*pi)+correction[i]+arb(0, xpad)
                assert inverse > 3
                gauge.append(1/inverse)
            if heavy and observe_heavy is not None:
                observe_heavy(counts, gauge)
            squares = [(v+arb(0, ypad)).exp() for v in logs]
            traces = [sum(squares[i:i+3]) for i in (0, 3, 6)]
            dx = []
            for i in range(4):
                gauge_term = dot(sm_rows[i], gauge)
                if heavy:
                    gauge_term += sum(n*dot(mat[i], gauge) for n, mat in zip(counts, scalar_rows))
                yukawa_term = (heavy_yukawa_rows[i] if heavy and heavy_yukawa_rows is not None
                               else dot(yukawa_rows[i], traces))
                dx.append(-gauge_term/(8*pi**2)+yukawa_term/(32*pi**3))
            trace = 3*(traces[0]+traces[1])+traces[2]
            dy = []
            for f, row in enumerate(sm["C"]):
                # 任意夸克混合时，对面味平方的对角元在零与其总迹之间。
                other = hull(0, traces[1-f].upper()) if logs and f < 2 else 0
                dy.extend((3*(v-other)+2*(trace-4*pi*dot(row, gauge)))/(16*pi**2)
                          for v in squares[3*f:3*f+3])
            assert all(abs(dt*d) < xpad for d in dx[:3]) and all(abs(dt*d) < ypad for d in dy)
            correction = [v+dt*d for v, d in zip(correction, dx)]
            logs = [v+dt*d for v, d in zip(logs, dy)]
        if not heavy and heavy_projection is not None and reset_light_projection:
            # 同参数、同源端的两个高度在首个重阈值以下有完全相同的流。
            correction[3] = arb(0)
    return correction


def log_product(w):
    _, u, e, d, _ = mass_shifts(w)
    return 67*u+23*e+44*d


def one_loop_point():
    left, right = q("-.425041232201"), q("-.425041232199")
    target = -2*pi*dot(monitor, source)/117
    assert log_product(left) > target > log_product(right)
    w = left.union(right)
    log_p_at_source = -2*pi*dot((5, -3, -2), source)/117
    _, u, e, _, _ = mass_shifts(w)
    return w, q("117/44")*(u+e-log_p_at_source)


def edges(v):
    return tuple(float(t) for t in (v.lower(), v.upper()))


def verify():
    assert dot(monitor, sm["BETA"]).contains(0) and sum(monitor) == 0
    assert all((dot(monitor, beta)-v).contains(0) for (beta, _), v in
               zip(species, (-90, 67, 23, 44, -44)))
    masses = actual_grids(range(36, 44))
    w, length = one_loop_point()
    print("一圈参数及匹配尺度 GeV", edges(w), edges(1000*length.exp()), flush=True)
    window = q("2").log()
    # 在此范围内消元函数的导数为负，乘以两个负、两个正的一次因子
    # 后，分子为 w(9000w²-2130w-1590)。
    assert 9000*q("-.34")**2-2130*q("-.34")-1590 > 0
    cuts = [-52, -48, -44, -40, -38, -37, -36, -35, -34]
    for yukawa in (False, True):
        corr = evolve(masses, w, length, yukawa, 768)
        d12, d32 = corr[0]-corr[1], corr[2]-corr[1]
        assert q("1.36") < d12 < q("1.95") and q(".10") < d32 < q(".90")
        print("轻汤川", yukawa, "一圈点上的两圈差 12、32", edges(d12), edges(d32))
        margins = []
        for a, b in zip(cuts, cuts[1:]):
            wbox = hull(q(a)/100, q(b)/100)
            offsets = [(-1, 1)] if a < -38 else [(-1, 0), (0, 1)]
            for lo, hi in offsets:
                lbox = length+hull(lo, hi)*window
                projected = evolve(masses, wbox, lbox, yukawa, 768)[3]
                # 三种耦合距任一共值的最大偏差至少为这项投影除以其一范数。
                projection = dot(monitor, source)+117*log_product(q(b)/100)/(2*pi)+projected
                margins.append(projection.lower()/sum(abs(v) for v in monitor))
        assert min(margins) > q(".034")
        print("整窗各参数盒公共误差下界的最小值", edges(min(margins)), flush=True)


if __name__ == "__main__":
    verify()
