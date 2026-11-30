"""加入九个源端轻汤川本征值时，逐一检验第 37–67 枚的整个高能窗。"""
from pathlib import Path
from runpy import run_path

from flint import arb

light = run_path(str(Path(__file__).with_name("ch39-high-branch-light-yukawa.py")))
charged, q = light["charged"], light["q"]


def exclude(tables, *, heavy_rows=None, margin=None):
    margin = q(".20") if margin is None else margin
    lo, hi = q("-.45"), q("-.40")
    length = arb("1e12").log().union(arb("1e13").log())
    pending = [((lo+(hi-lo)*i/4).union(lo+(hi-lo)*(i+1)/4),length,0) for i in range(4)]
    bounds = []
    while pending:
        w,ell,depth = pending.pop()
        assert depth < 15
        value = light["projected"](tables,w,ell,(1,-3,2),512,heavy_rows=heavy_rows)
        if value > margin:
            bounds.append(value.lower())
        elif 100*w.rad() > ell.rad():
            pending.extend((part,ell,depth+1) for part in
                           (w.lower().union(w.mid()), w.mid().union(w.upper())))
        else:
            pending.extend((w,part,depth+1) for part in
                           (ell.lower().union(ell.mid()), ell.mid().union(ell.upper())))
    return min(bounds)


def verify():
    model, _, _ = charged["equal"]["shell"]()
    reference = charged["spectra"](model,35)
    for h in range(37,68):
        target = charged["spectra"](model,h)
        tables = [a+12*b for a,b in zip(reference,target)]
        lower = exclude(tables)
        assert lower > q(".20")
        print(h, "含轻汤川时超荷减三倍弱加两倍色的正下界", float(lower), flush=True)


if __name__ == "__main__":
    verify()
