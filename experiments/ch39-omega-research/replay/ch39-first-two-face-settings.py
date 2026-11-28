"""两个实际零点的精确配权区间与首个可单独选定钟平均制备的零点。"""
from functools import reduce
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpq

root = Path(__file__).resolve().parent
face = run_path(str(root/"ch39-clock-face-color-threshold.py"))


def verify():
    ctx.prec = 256
    rows, vertices = face["mixed"]["sharp"]["admissible_vertices"]()
    oriented = rows+[tuple(-k for k in r) for r in rows]
    target = tuple(v if i!=3 else fmpq(0) for i,v in enumerate(vertices[3]))+tuple(
        v if i==3 else fmpq(0) for i,v in enumerate(vertices[3]))
    corners = []
    for v in vertices:
        active = [(i,w) for i,w in enumerate(v) if w]
        for signs in product((0,8),repeat=len(active)):
            p = [fmpq(0)]*16
            for (i,w),s in zip(active,signs):
                p[i+s] = w
            if tuple(p) != target:
                corners.append([a-b for a,b in zip(target,p)])
    assert len(corners) == 255
    bounds = []
    unique = [True]*32
    for length in (3,4):
        coeff = face["fourier_means"](length)
        first = []
        for i,z in enumerate(acb.zeta_zeros(1,32)):
            clocks = face["static"]["shell"]["geo"]["phases"](z.imag)
            c = [arb(0)]*12
            for (x,y),g in coeff.items():
                phase = clocks[724]**x*clocks[804]**y
                for k in range(12):
                    c[k] += (g[k]*phase**k).real
            assert c[0].contains(1)
            scores = face["scores"](c,oriented)
            gaps = [sum(arb(d)*s for d,s in zip(direction,scores) if d) for direction in corners]
            if i<2:
                first.append(gaps)
            minimum = reduce(arb.min,gaps)
            assert not minimum.contains(0)
            unique[i] = unique[i] and minimum>0
        for v,w in zip(*first):
            if v>0 and w>0:
                continue
            assert (v>0>w or w>0>v)
            bounds.append((-w/(v-w), v>w))
    assert unique == [False]*31+[True]
    lower = reduce(arb.max, (p for p,above in bounds if above))
    upper = reduce(arb.min, (p for p,above in bounds if not above))
    assert arb(".75480715533953") < lower < arb(".75480715533954")
    assert arb(".81162079824947") < upper < arb(".81162079824948")
    assert lower < arb(4)/5 < upper
    print("前两枚中第一枚的严格概率范围", lower.str(17), upper.str(17))
    print("首次可独立选中两类面作用目标的实际零点编号", unique.index(True)+1)


if __name__ == "__main__":
    verify()
