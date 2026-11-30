"""对称平滑素数幂的对数位置，认证完整壳判据在算术侧与有限零点侧的锐半径。"""
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
sixth = run_path(str(here / "ch39-sixth-shortest-arc-readout.py"))
window = sixth["window"]
width = arb(1) / 32
cap = arb(13) / 4096


def spline(distance, derivative=0):
    """十二重均匀卷积。截幂形式也覆盖结点及支撑外部。"""
    x = (width - distance) * 192
    power = 11 - derivative
    # -1 给出从距离到支撑右端的积分，0 给函数值，2 给二阶导数。
    value = sum((-1)**j * comb(12, j) * (x-j).max(0)**power for j in range(7))
    return value * 192**(derivative + 1) / factorial(power)


def candidates():
    out = {}
    for u in range(1, 530, 2):
        length = sixth["geometry"]["shortest_above_floor"](u)
        if length is not None:
            out[u] = 12 * ((arb(length.numerator) / length.denominator).sqrt() / 2).asin()
    assert set(out) == {3, 5, 7, 9, 11, 13, 15, 17, 19, 23, 41}
    return out


def exclude_other_shells(freqs):
    # 赤道经纬格覆盖给出其余壳 f <= 12 asin(1/20)。
    assert 12 * (arb(1) / 20).asin() + cap + width < arb(2).log()
    error = sixth["tail"](700, arb("4.1"))
    assert error < arb(".155")
    assert max(freqs.values()) + cap < arb("4.1") and arb("4.1") + width < arb(64).log()
    atoms = [(arb(n).log(), arb(p).log() / arb(n).sqrt()) for n in range(2, 64)
             if (p := sixth["prime"]["prime_base"](n))]
    for u, freq in freqs.items():
        if u == 17:
            continue
        low = high = arb(0)
        for center, weight in atoms:
            distance = abs(freq - center)
            if distance - cap > width:
                continue
            # 对称单峰密度在正半轴递减。
            low += weight * spline(distance + cap)
            high += weight * spline((distance - cap).max(0))
        assert high + error < 1 or low - error > 2, (u, low, high)


def finite_curve(freq):
    count = window["count_zeros"](700)
    assert count == 414
    zeros = acb.zeta_zeros(1, count)
    heights = [z.imag for z in zeros]
    assert len(zeros) == count and all(z.real == arb(1)/2 for z in zeros)
    assert 0 < heights[0] and heights[-1] < 700
    assert all(t < s for t, s in zip(heights, heights[1:]))
    cosines = [(t, -2 * (t/384).sinc()**12 * (t*freq).cos()) for t in heights]
    pole = arb(1)/2
    exponentials = [(pole, (pole*freq).exp() * window["hyperbolic_window"](pole))]
    for j in range(192):
        t = arb(5)/2 + 2*j
        exponentials.append((t, -(-t*freq).exp() * window["hyperbolic_window"](t)))
    first = arb(5)/2 + 2*192
    decay = freq - width - cap
    ratio = ((first+2)/first)**2 * (-2*decay).exp()
    assert ratio < 1
    tail = first**2 * (-first*decay).exp() / (1-ratio)
    assert tail < arb("1e-105")

    def evaluate(h, derivative):
        if derivative == "average":
            total = sum(c * ((t*h).sinh() / (t*h)) for t, c in exponentials)
            harmonic = sum(c * (t*h).sinc() for t, c in cosines)
            return total + harmonic + arb(0, tail.upper())
        total = sum(c * t**derivative * (t*h).cosh() for t, c in exponentials)
        harmonic = sum(c * t**derivative * (t*h).cos() for t, c in cosines)
        return total + (harmonic if derivative == 0 else -harmonic) + arb(0, tail.upper())
    return evaluate


def crossing(name, curve):
    assert 1 < curve(arb(0), 0) < 2 < curve(cap, 0)
    assert curve(cap, "average") > 2
    for i in range(64):
        cell = (arb(i) + arb(1)/2 + arb(0, arb(1)/2)) * cap / 64
        assert curve(cell, 2) > 0, (name, i)
    roots = []
    for mode, label in ((0, "所有对称核"), ("average", "所有中心单峰对称核")):
        lo, hi = arb(0), cap
        for _ in range(48):
            mid = (lo+hi)/2
            read = curve(mid, mode)
            if read < 2:
                lo = mid
            else:
                assert read > 2
                hi = mid
        assert hi-lo < arb("2e-17")
        roots.append(lo.union(hi))
        print(name, label, "保证半径的上确界", roots[-1].str(16))
    return roots


def verify():
    ctx.prec = 160
    freqs = candidates()
    exclude_other_shells(freqs)
    freq = freqs[17]
    delta = freq - arb(2).log()
    assert 0 < delta-cap < delta+cap < width
    assert freq+cap+width < arb(3).log()
    mass = arb(2).log()/arb(2).sqrt()

    def arithmetic(h, derivative):
        if derivative == "average":
            return mass * (spline(delta-h, -1) - spline(delta+h, -1)) / (2*h)
        return mass * (spline(delta+h, derivative) + spline(delta-h, derivative)) / 2

    exact = crossing("素数幂侧", arithmetic)
    finite = crossing("414 枚零点", finite_curve(freq))
    assert arb(".001") < finite[0] < exact[0] < finite[1] < cap
    assert exact[0] < exact[1] < cap
    return exact, finite


if __name__ == "__main__":
    verify()
