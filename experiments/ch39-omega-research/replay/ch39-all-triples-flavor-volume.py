"""枚举十九站所有三点支撑，用八个实际零点的六味行列式作必要检验。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-boundary-flavor-absorption.py")))
local = model["local"]


def verify():
    ctx.prec = 160
    sites = local["shell"]["geo"]["sites"]
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    supports = list(combinations(range(19),3))
    ratio_limit = arb(1)
    for c,w in zip(model["inputs"]["CENTERS"][:6],model["inputs"]["WIDTHS"][:6]):
        center, width = arb(c),arb(w)
        ratio_limit *= (center-width)/(center+width)
    ratios = {t:[] for t in supports}
    for n in (11429,11430,11431,11432,11433,2346312,94,13):
        height = acb.zeta_zero(n).imag
        up,down = [local["light_basis"](height,q)[1] for q in (4,-2)]
        surviving = []
        for t in supports:
            def volume(frame):
                return abs(acb_mat([[frame[i,j] for j in range(3)] for i in t]).det())
            ratio = volume(up)/volume(down)
            assert ratio.is_finite() and ratio > 0
            seen = ratios[t]
            seen.append(ratio)
            lower = min(x.lower() for x in seen)/max(x.upper() for x in seen)
            upper = min(x.upper() for x in seen)/max(x.lower() for x in seen)
            assert lower > ratio_limit or upper < ratio_limit
            if lower > ratio_limit:
                surviving.append(t)
        if n in (2346312,94,13):
            print("截至所列第",n,"枚后，可通过乘积盒必要检验的三点组",len(surviving))
            assert len(surviving) == {2346312:27,94:18,13:15}[n]
    fixed = [t for t in supports if set(t) == {rotate[i] for i in t}]
    assert len(supports) == 969 and len(fixed) == 6
    assert not set(fixed).intersection(surviving)
    assert all(len(set(t).intersection(model["boundary"])) == 2 for t in surviving)
    orbits = {min(tuple(sorted(word)) for word in
                  (t,tuple(rotate[i] for i in t),tuple(rotate[rotate[i]] for i in t)))
              for t in surviving}
    assert len(orbits) == 5
    print("十五组的五个三循环轨道代表",sorted(orbits))


if __name__ == "__main__":
    verify()
