"""两个相邻真实零点及其反号处的四个联合正盒，与原有两盒合计严格密度下界。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
baseline = run_path(str(ROOT / "ch39-consecutive-actual-gauge-48067.py"))
joint, square = baseline["joint"], baseline["square"]
RADIUS = "0.006"
OLD_CODE = (16491493, 154265)


def centered_strength(angles):
    """零动量事先确认为赢家后，五条链标量部分给出凝聚模方的一半。"""
    a, b = angles
    axis_squared = arb(8741547) / 12563572
    commutator_loss = (1 - axis_squared) * a.sin()**2 * b.sin()**2
    return a.cos() + b.cos() - arb(3)/2 - commutator_loss


def verify_square(model, reference, center, index):
    radius = arb(RADIUS)
    strength = centered_strength([x + arb(0, radius.upper()) for x in center])
    assert strength > arb(".49196")
    records = []
    for i, j in product((-1, 1), repeat=2):
        target = [x + k * radius/2 for x, k in zip(center, (i, j))]
        anchor = [x.mid() for x in target]
        # 每个真实子盒都被这个以精确二进中心作基准的盒覆盖。
        pad = max(abs(x-y).upper() for x, y in zip(target, anchor))
        cover = (radius/2 + pad).upper()
        hgap, mass_floor = joint["matter_box"](anchor, cover)
        assert hgap > 0 and mass_floor > 0
        phases = {key: acb(0, x).exp() for key, x in zip(square["keys"], anchor)}
        tables = square["tables_for"](model, reference, phases, cover)
        root = square["root_region"](tables)
        _, inside = square["decade"]["classify"](tables, root)
        assert inside > 0
        w, ell = root
        scale = 1000 * ell.exp()
        assert arb("-.45") < w < arb("-.4") and arb("1e15") < scale < arb("1e16")
        records.append((w, scale, hgap))
    print(index, "相位", [x.str(16) for x in center],
          "全方盒 J 下界", strength.lower().str(16), flush=True)
    print("四个子盒合计：w 下、上界，能标下、上界，希格斯得分隙下界",
          min(w.lower() for w, _, _ in records).str(14),
          max(w.upper() for w, _, _ in records).str(14),
          min(v.lower() for _, v, _ in records).str(14),
          max(v.upper() for _, v, _ in records).str(14),
          min(h.lower() for _, _, h in records).str(14), flush=True)


def verify():
    ctx.prec = 384
    data = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    heights = {n: baseline["indexed_height"](data, n) for n in (35, 48067, 48068)}
    model, ref = square["geometry"](heights[35])
    radii = [arb(joint["RADIUS"]), arb(RADIUS), arb(RADIUS)]
    assert joint["RADIUS"] == "0.001"
    centers = [[(2*x+1)*arb.pi()/2**24 for x in OLD_CODE]]
    for n in (48067, 48068):
        phases = model["phases"](heights[n])
        angles = [phases[k].arg() for k in square["keys"]]
        verify_square(model, ref, angles, n)
        centers.append(angles)
    boxes = [(tuple(s*x for x in c), r)
             for c, r in zip(centers, radii) for s in (-1, 1)]
    gaps = []
    for (a, ra), (b, rb) in combinations(boxes, 2):
        distance = max(abs(acb(0, x-y).exp().arg()).lower() for x, y in zip(a, b))
        gaps.append((distance - ra - rb).lower())
    assert len(gaps) == 15 and min(gaps) > arb(".01")
    density = 2 * sum(r**2 for r in radii) / arb.pi()**2
    assert (density * arb.pi()**2 * 10**6).contains(146)
    assert density > arb(".000014792")
    print("六盒的两两最小净距下界", min(gaps).str(15),
          "六盒归一面积", density.str(16), flush=True)


if __name__ == "__main__":
    verify()
