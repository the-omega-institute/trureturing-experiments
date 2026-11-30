"""第 48067、48068 枚均有唯一规范交点和正汤川强度，二者的高度中点全窗无根。"""
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
joint = run_path(str(ROOT / "ch39-joint-gauge-yukawa-rh-density.py"))
square = joint["square"]
DIGEST = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def candidate(data, model):
    # 浮点相位距离只提议编号。后面的编号、规范和物质验证均使用区间。
    heights = np.array([int.from_bytes(data[i:i+12], "big")/2**80
                        for i in range(0, len(data), 12)])
    angles = heights[:, None]*np.array([float(model[k]) for k in ("a", "b")])
    def distance(point):
        return np.max(abs((angles-point+np.pi) % (2*np.pi)-np.pi), axis=1)
    scores = np.min([distance(sign*angles[n-1]) for n in (10594, 12207)
                     for sign in (1, -1)], axis=0)
    return 1 + int(np.argmin(np.maximum(scores[:-1], scores[1:])))


def indexed_height(data, n):
    numerator = int.from_bytes(data[12*(n-1):12*n], "big")
    center, radius = arb(numerator)/2**80, arb(1)/2**81
    left, right = center-radius, center+radius
    assert (left.zeta_nzeros().unique_fmpz(), right.zeta_nzeros().unique_fmpz()) == (n-1, n)
    def hardy(t):
        theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
        value = acb(0, theta).exp()*acb(arb(1)/2, t).zeta()
        assert value.imag.contains(0)
        return value.real
    assert hardy(left)*hardy(right) < 0
    return left.union(right)


def gauge(model, reference, phases, seed):
    target = square["charged"]["phase_spectra"](model, phases, radius_text="1e-12")
    tables = [r+12*v for r, v in zip(reference, target)]
    assert len(tables) == len(square["charged"]["charges"])
    assert all(len(row) == 117 for row in tables)
    decade = square["decade"]
    if seed is None:
        excluded, contained = decade["classify"](tables, None)
        assert contained == 0 and excluded > 0
        print("算术中点排除盒数", excluded, flush=True)
        return
    w, ell = seed
    # 较宽的收缩盒接收全窗可能的根，收缩盒与精细界由同一个原程序认证。
    box = (arb(w)+arb(0, arb("2e-6")), arb(ell)+arb(0, arb("1e-4")))
    refined = decade["branches"]["root_box"](tables, w, ell, 117, refine=True)
    assert all(wide.contains(narrow) for wide, narrow in zip(box, refined))
    excluded, contained = decade["classify"](tables, box)
    assert contained > 0 and arb("-.45") < box[0] < arb("-.4")
    assert arb("1e15") < 1000*box[1].exp() < arb("1e16")
    print("根的 w 与能标 GeV", refined[0].str(13), (1000*refined[1].exp()).str(14),
          "排除盒、归入同一收缩盒的盒数", excluded, contained, flush=True)


def matter(angles):
    centers = [x.mid() for x in angles]
    radius = arb("1e-12")
    assert all((c+arb(0, radius.upper())).contains(x) for c, x in zip(centers, angles))
    score_gap, strength_floor = joint["matter_box"](centers, radius)
    assert score_gap > 0 and strength_floor > arb(".49")
    source = joint["matter"]["src"]
    native = source["ground"]["regge"]["native"]
    with patch.dict(native, dict(zip(("a", "b"), angles))):
        terms = source["noncommuting_terms"](arb(1))
        block = source["at_fiber"]((0, 0, 0, 0), terms)[0]
        eig = block.eig(multiple=True)
        assert all(v.imag.contains(0) for v in eig)
        levels = sorted((v.real for v in eig), key=lambda v: float(v.mid()))
        assert len(levels) == 4 and levels[0] < levels[1]
    grid = joint["matter"]["fiber"]["grid"]
    m = sum(w[0] for w in grid["words"](arb(1), *angles)) - 4
    assert m/2 > arb(".49")
    print("共有最低动量 (0,0,0,0)，希格斯得分隙下界", score_gap.str(12),
          "原右源 J=m/2", (m/2).str(17), flush=True)


def verify():
    ctx.prec = 384
    data = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert len(data) == 72152*12 and sha256(data).hexdigest() == DIGEST
    first = candidate(data, joint["matter"]["fiber"]["shell"])
    assert first == 48067
    ref_height = indexed_height(data, 35)
    left, right = [indexed_height(data, n) for n in (first, first+1)]
    midpoint = (left+right)/2
    assert left < midpoint < right
    model, reference = square["geometry"](ref_height)
    for label, height, seed in (
        (first, left, ("-.43753266019", "28.7084682767")),
        (first+1, right, ("-.44305296390", "28.7682758889")),
        ("两高度算术中点", midpoint, None),
    ):
        phases = model["phases"](height)
        angles = [phases[k].arg() for k in square["keys"]]
        print(label, "高度", height.str(24), "钟角", [a.str(13) for a in angles], flush=True)
        gauge(model, reference, phases, seed)
        matter(angles)


if __name__ == "__main__":
    verify()
