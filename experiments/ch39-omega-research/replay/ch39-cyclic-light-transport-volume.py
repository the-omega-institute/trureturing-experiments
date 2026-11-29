"""用原站色块的奇异值量化连续投影三代轻空间的体积损失。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))
shell = native["shell"]
PAIRS = [(i,j) for i in range(19) for j in range(i,19)]


def block_singular_values(height):
    projectors = []
    for charge in (-9,4,5):
        lap = shell["laplacian"](charge, height)
        k = native["boundary_embedding"](lap)
        adj = k.conjugate().transpose()
        projectors.append(k*(adj*k).solve(adj))
    values = []
    for i,j in PAIRS:
        moduli = [abs(projector[i,j]) for projector in projectors]
        # 区间的上下端点分别排序可覆盖排序交换。
        lo = sorted(v.lower() for v in moduli)
        hi = sorted(v.upper() for v in moduli)
        values.extend(a.union(b) for a,b in zip(lo,hi,strict=True))
    return values


def enclose_window(index):
    center = acb.zeta_zero(index).imag
    parts = 32
    radius = arb(1)/(200*parts)
    enclosure = None
    for k in range(parts):
        values = block_singular_values(center+(2*k+1-parts)*radius+arb(0,radius))
        if enclosure is None:
            enclosure = values
        else:
            enclosure = [a.union(b) for a,b in zip(enclosure,values,strict=True)]
    return enclosure


def mean_loss(a,b):
    differences = [(s-t).abs_lower()**2 for s,t in zip(a,b,strict=True)]
    squared = sum((1 if i==j else 2)*sum(differences[3*q:3*q+3])
                  for q,(i,j) in enumerate(PAIRS))
    return (squared/18).lower()


def verify():
    ctx.prec = 192
    initial = enclose_window(2346312)
    previous = initial
    survival = arb(1)
    for step in range(1,33):
        current = enclose_window(2346312+step)
        loss = mean_loss(previous,current)
        assert 0 <= loss < 1
        survival *= 1-loss
        if step in (2,8,16,32):
            if step == 2:
                assert mean_loss(initial,current) > arb(".01257")
            if step == 32:
                assert 1-survival > arb(".13956")
            print(step, "至少一态累计损失", (1-survival).lower().str(8),
                  "直接跨两端的混合态损失", mean_loss(initial,current).str(8), flush=True)
        previous = current


if __name__ == "__main__":
    verify()
