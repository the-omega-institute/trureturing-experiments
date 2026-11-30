"""包围同一对相邻零点间，三支规范交点穿过 w=-0.45 窗边的两个高度段。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
baseline = run_path(str(ROOT / "ch39-consecutive-actual-gauge-48067.py"))
square = baseline["square"]
decade, charged, equal = (square[key] for key in ("decade", "charged", "equal"))
finite = baseline["joint"]["gauge"]

# 每列依次是外段左端、内段左端、内段右端、外段右端。
CASES = [
    (("39046.07933", "39046.0793347", "39046.0793354", "39046.07934"), "28.842082", 1),
    (("39046.31967", "39046.3196770", "39046.3196778", "39046.319685"), "28.841757", -1),
]


def edge_speed(model):
    keys = square["keys"]
    counts = [0] * len(model["sites"])
    for i, j, chord, _ in model["edges"]:
        if chord in keys:
            counts[i] += 1
            counts[j] += 1
    theta = model["theta"]
    frequency = max(abs(theta(key) - theta(244)).upper() for key in keys)
    angle = (16 * model["rho"] * max(theta(key).upper() for key in keys)).sqrt()
    assert 0 < angle < arb.pi()
    return max(counts) * angle / angle.sin() * frequency


def threshold_tables(model, reference, speed, height):
    phases = model["phases"](height.mid())
    tables = []
    for charge, ref in zip(charged["charges"], reference):
        levels = charged["arc"]["light_levels"](
            model, phases, charge=charge, scan=(0, 16), radius_text="1e-12"
        )
        move = arb(0, (abs(charge) * speed * height.rad()).upper())
        levels = [v + move for v in levels]
        assert len(levels) == 9 and all(0 < v < 16 for v in levels)
        target = [x.log()/2 - arb(32).log() for x in levels]
        tables.append(ref + 12 * target)
    return tables


def family_box(tables, ell0):
    # 收缩盒跨过原窗的左边，因而可以跟踪已经离窗的真实延拓。
    w, ell = arb("-.45"), arb(ell0)
    rw, rl = arb(".00025"), arb(".0045")
    wb, lb = w + arb(0, rw), ell + arb(0, rl)
    mass = (tables[0], charged["high"])
    for logs, shift in zip(tables, decade["flow"]["mass_shifts"](wb)):
        assert max(x.upper() for x in logs) + shift < 0 < charged["high"] + shift
    (a, c), (b, d) = equal["transverse"]["sensitivity"](
        mass, wb, lb, 1024, species_light=tables, split_down=True
    )
    det = a.mid()*d.mid() - b.mid()*c.mid()
    assert not (a*d-b*c).contains(0)
    rows = ((d.mid()/det, -b.mid()/det), (-c.mid()/det, a.mid()/det))
    end = equal["taylor"]["end"](mass, w, ell, species_light=tables, split_down=True)
    f, g = end[0]-end[1], end[2]-end[1]
    update = []
    for i, (u, v) in enumerate(rows):
        ew, el = int(i == 0)-u*a-v*c, int(i == 1)-u*b-v*d
        remainder = abs(ew)*rw + abs(el)*rl
        correction = u*f + v*g
        assert (abs(correction) + remainder) / (rw, rl)[i] < 1
        update.append(((w, ell)[i] - correction, ew, el))
    refined = (wb, lb)
    for _ in range(6):
        dw, dl = refined[0]-w, refined[1]-ell
        refined = tuple(z.intersection(c0 + ew*dw + el*dl)
                        for z, (c0, ew, el) in zip(refined, update))
    assert wb < arb("-.4")
    assert arb("1e15") < 1000*lb.exp() < arb("1e16")
    # 此处 contained 只表示所有原窗候选都落入跨边收缩盒。
    # 给定高度是否真有窗内根，由盒内唯一根位于窗边的哪一侧决定。
    excluded, contained = decade["classify"](tables, (wb, lb))
    assert excluded + contained > 0
    return refined


def verify():
    ctx.prec = 384
    data = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    left, r0, right = [baseline["indexed_height"](data, n) for n in (48067, 35, 48068)]
    mid = (left + right)/2
    model, _ = square["geometry"](r0)
    reference = charged["phase_spectra"](model, model["phases"](r0), radius_text="1e-12")
    finite["heavy_gap"](model)
    speed = edge_speed(model)
    for ends, ell0, first_sign in CASES:
        points = list(map(arb, ends))
        assert all(a < b for a, b in zip(points, points[1:]))
        side = (left, mid) if first_sign == 1 else (mid, right)
        assert side[0] < points[0] < points[-1] < side[1]
        for lo, hi in ((0, 3), (1, 2)):
            heights = points[lo].union(points[hi])
            tables = threshold_tables(model, reference, speed, heights)
            _, ell = family_box(tables, ell0)
            print("连续高度段", ends[lo], ends[hi], "根的 L 范围",
                  ell.lower().str(15), ell.upper().str(15), flush=True)
        for height, sign in zip(points, (first_sign, first_sign, -first_sign, -first_sign)):
            tables = threshold_tables(model, reference, speed, height)
            w, ell = decade["branches"]["root_box"](tables, "-.45", ell0, 117, refine=True)
            assert sign * (w + arb(".45")) > 0
            assert arb("-.4") > w and arb("1e15") < 1000*ell.exp() < arb("1e16")
            print("有理高度", height.str(18), "w+0.45", (w+arb(".45")).str(12),
                  "全窗根数", int(sign == 1), flush=True)


if __name__ == "__main__":
    verify()
