"""一个原壳标量三角的有向钟读数，以及一点格正平方作用的刚度门槛。"""

from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))
shell = local["shell"]


def threshold():
    def boundary(a):
        return 4*a - 3 - Fraction(1, 64) - 2*(1-a*a)**2

    lo, hi = Fraction(3, 4), Fraction(1)
    for _ in range(100):
        mid = (lo+hi)/2
        if boundary(mid) > 0:
            hi = mid
        else:
            lo = mid
    assert boundary(lo) < 0 < boundary(hi)
    left = arb(lo.numerator)/lo.denominator
    right = arb(hi.numerator)/hi.denominator
    a = left.union(right)
    axis = local["axis"]
    coefficient = 36*(3*axis*axis+2*axis-1)
    assert coefficient > 56
    critical = 28+16*a-32*a*a+coefficient*(1-a*a)**2
    assert arb("31.4117321532") < critical < arb("31.4117321534")
    print("分支边界的共同半迹及平方刚度阈值", a.str(14), critical.str(14))


def verify():
    threshold()
    path = (0, 2, 7)
    assert local["loop"](path)[0] == (2, -1)
    assert local["loop"]((0, 6, 7))[0] == (-1,)
    assert local["loop"]((0, 6, 8))[0] == (-2,)
    links = [local["edges"][i, j] for i, j in zip(path, path[1:]+path[:1])]
    reference = prod(g for _, g in links)
    for n in (39, 87, 160, 169, 170):
        a, b, p, product, linear, required = local["torque"](n)
        phases = shell["phases"](local["acb"].zeta_zero(n).imag)
        clocks = {0: 1, 2: phases[804], -1: phases[724].conjugate()}
        reading = (prod(g*clocks[k] for k, g in links)*reference.conjugate()).real
        measured = reading - a*b
        assert abs(measured-p) < arb("1e-40") and (measured-p).contains(0)
        axis = local["axis"]
        q = axis*measured
        center = q*(1-(linear-72*(1-axis*axis)*product)/32)
        slope = 64*(p*axis-center)*p
        assert abs(slope-required) < arb("1e-40") and (slope-required).contains(0)
        print(n, "三角读出的正弦积与平方项补偿斜率", measured.str(13), slope.str(13))


if __name__ == "__main__":
    verify()
