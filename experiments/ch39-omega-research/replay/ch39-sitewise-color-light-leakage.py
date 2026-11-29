"""两枚实际零点闭窗上的逐站色输运与三代轻核。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))
shell = native["shell"]
boundary, interior = native["BOUNDARY"], native["INTERIOR"]


def squared(value):
    return value.real**2 + value.imag**2


def verify():
    ctx.prec = 192
    assert boundary == [8,7,6] and interior[0] == 0
    parts = 64
    for number in (2346312,2346314):
        center = acb.zeta_zero(number).imag
        radius = arb(1)/(200*parts)
        for k in range(parts):
            height = center+(2*k+1-parts)*radius + arb(0,radius)
            maps = [native["boundary_embedding"](shell["laplacian"](q,height)) for q in (-9,4,5)]
            pairs = [[squared(matrix[0,b]) for matrix in maps] for b in range(3)]
            for entries in pairs:
                assert all(value > arb(".0008") for value in entries)
                assert all(abs(a-b) > arb(".0003") for a,b in combinations(entries,2))
            for matrix in maps:
                assert all(squared(matrix[i,0]) > arb(".0008") for i in interior)
                assert sum(squared(matrix[0,b]) for b in range(3)) < arb(".154")
                assert sum(squared(matrix[i,1]) for i in interior) < arb("1.022")
            if number == 2346312:
                assert all(a > arb(".0411") for a in pairs[1])
            else:
                assert pairs[1][0] < arb(".00323")
    leakage = (arb(".0411").sqrt()-arb(".00323").sqrt())/(arb("1.154")*arb("2.022")).sqrt()
    assert leakage > arb(".09551") and leakage**2 > arb(".00912")
    print("保持共同高度轻核的逐站色群是共同对角环面；跨窗至少一个轻态进入重空间的概率超过 0.912%。")


if __name__ == "__main__":
    verify()
