"""在第11366枚原弱钟上求二格、四格周期盒的单希格斯基态与逐键负载。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "ch39-regge-prime-clock-smooth-midpoints.py"))


def maximizing_momenta(half_traces, size):
    # 每链的厄米部两个本征值为 cos(k+c) 与 cos(k-c)。
    maxima, choices = [], []
    for half in half_traces:
        angle = half.acos()
        values = []
        for index in range(size):
            k = 2*arb.pi()*index/size
            values.append(max((k+angle).cos(), (k-angle).cos()))
        best = max(values)
        indices = {j for j, value in enumerate(values) if value.overlaps(best)}
        assert all(values[j] < best for j in range(size) if j not in indices)
        choices.append(indices)
        maxima.append(best)
    modes = {k for k in product(*choices[:4]) if -sum(k) % size in choices[4]}
    return sum(maxima), modes


def check_superposition(size, angle, overlap):
    """对两自由复系数的全部二次单项式逐站验算，包含格边界处。"""
    mode = (size//4, size//2, -size//4, size//2)
    unit = [acb(0, 2*arb.pi()*i/size).exp() for i in range(size)]
    # 在 U 本征基中，对应 +k 的第一色取本征相 e^(-ic)。
    colors = [acb(0, -angle).exp(), acb(0, angle).exp()]
    for x in product(range(size), repeat=4):
        s = sum(i*j for i, j in zip(x, mode)) % size
        s1 = (s+mode[0]) % size
        here = (unit[s], unit[-s % size])
        there = (unit[s1], unit[-s1 % size])
        # 异色正交且 U 对角，两个交叉单项式的系数精确为零。
        for at, end, eigen in zip(here, there, colors):
            assert abs(abs(at)**2-1) < arb("1e-45")
            assert abs((at.conjugate()*eigen*end).real-overlap) < arb("1e-45")
        # 中心换元 g_x=(-1)^(x1+x3) 在有限周期格逐方向有效。
        g = (-1)**(x[0]+x[2])
        for j, step in enumerate(((1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1), (-1,-1,-1,-1))):
            neighbor = tuple((i+d) % size for i, d in zip(x, step))
            assert g*(-1)**(neighbor[0]+neighbor[2]) == (-1 if j in (0,2) else 1)


def verify():
    ctx.prec = 192
    zero = acb.zeta_zero(11366)
    assert zero.real == arb(1)/2
    shell = source["native"]
    a, b = [(shell[key]*zero.imag).cos() for key in ("a", "b")]
    c = 1-2*(1-a*a)*(1-b*b)*(1-arb(8741547)/12563572)
    assert arb("0.07196987") < a < arb("0.07196988") and -1 < b < 0 < c
    traces = (a, b, a, b, c)
    uniform = sum(traces)
    assert uniform < 4
    value, modes = maximizing_momenta(traces, 2)
    assert abs(value-(2*a-2*b+c)) < arb("1e-45") and modes == {(0,1,0,1)}
    assert arb("3.02788312") < value < arb("3.02788313") < 4
    print("二格 T 及唯一极小场", value.str(16), "H=0")

    overlap = (1-a*a).sqrt()
    for size in (4, 8):
        value, modes = maximizing_momenta(traces, size)
        m, l = size//4, size//2
        assert modes == {(m,l,-m % size,l), (-m % size,l,m,l)}
        assert abs(value-(2*overlap-2*b+c)) < arb("1e-45")
        assert arb("4.87875698") < value < arb("4.87875700")
        assert arb("0.99870340318") < (1+overlap)/2 < arb("0.99870340319")
        assert arb("89.74855999") < source["load_slope"](overlap) < arb("89.74856000")
        check_superposition(size, a.acos(), overlap)
        print("边长、模长平方、第一链负载、角亏导数", size,
              (value-4).str(15), ((1+overlap)/2).str(15), source["load_slope"](overlap).str(15))
    print("原均匀端点负载与角亏导数", ((1+a)/2).str(15), source["load_slope"](a).str(15))


if __name__ == "__main__":
    verify()
