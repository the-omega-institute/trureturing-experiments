"""五个真实零点的双钟方窗，各自可覆盖，任意两窗不能共享单位正背景。"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))
study = geometry["study"]
six = geometry["six"]
ticks = study["ticks"]
centers = (36, 53, 96, 104, 170)
exclusion_radius = arb(1)/10000
cover_radius = arb(1)/50000


def rectangles(grid, index, events):
    scale, far = grid
    reference = six["spectrum"](scale, 35, far)
    unit = (sum(v.log() for v in reference[:9]) / 9).exp()
    links = geometry["clock_links"](grid)
    for h in (35, *centers):
        sensitivity = arb(0)
        values = reference
        if h != 35:
            matrix = geometry["normalized"](scale, h, far) / unit
            green = matrix.inv()
            sensitivity = sum(2 * abs(matrix[i,j]) *
                              (green[i,i].real * green[j,j].real).sqrt() for i,j in links)
            values = six["spectrum"](scale, h, far)
        large_error = exclusion_radius * sensitivity
        small_error = cover_radius * sensitivity
        assert 0 <= small_error <= large_error < 1
        down = study["source"]["downward"]
        for value in values:
            z = value / unit
            assert z > 0
            # 大窗的下界用内包，小窗的共同上界用外包。
            inner = (down((1-large_error)*z), down(1/((1+large_error)*z)))
            outer = (-down(-(1+small_error)*z), -down(-1/((1-small_error)*z)))
            # 参考密度带负号，求下界时减去它的外包。
            for side, box in enumerate((outer, inner) if h == 35 else (inner, outer)):
                rate, end = box
                events[side][end].append((h, index, rate))


def areas(events, groups, count):
    active = {h:[0]*count for h in (35, *centers)}
    totals = [0]*len(groups)
    last = max(events)
    for end in sorted({0, *events}, reverse=True):
        need = {h:max(0, max(a-b for a,b in zip(active[h], active[35])))
                for h in centers}
        for j,group in enumerate(groups):
            totals[j] += (last-end)*max(need[h] for h in group)
        for h,i,rate in events.get(end, ()):
            active[h][i] += rate
        last = end
    return [arb(value)/ticks**2 for value in totals]


def verify():
    study["source"]["native"]["refresh_geometry"]()
    grids = six["grids"](37257,(632,804)) + six["grids"](78597,(632,724,804))
    clocks = {h:study["phase"](acb.zeta_zero(h).imag) for h in centers}
    pairs = list(combinations(centers, 2))
    for h,k in pairs:
        assert any(abs(clocks[h][d]-clocks[k][d]) > 2*exclusion_radius for d in (724,804))
    events = (defaultdict(list), defaultdict(list))
    for i,grid in enumerate(grids):
        rectangles(grid, i, events)
    separate = areas(events[0], pairs, len(grids))
    cover = areas(events[1], [(h,) for h in centers], len(grids))
    density = (exclusion_radius/arb.pi())**2
    print("十对相窗各自任取一点，共用背景所需总权的下界", [v.str(11) for v in separate])
    print("各窗整窗同用一份正背景的构造总权上界", [v.str(11) for v in cover])
    print("在双钟等分布条件下，每个大窗的正零点自然密度", density.str(12))
    assert min(separate) > arb("1.0034203")
    assert max(cover) < arb("0.979566")
    assert density > arb("1.0132e-9")


if __name__ == "__main__":
    verify()
