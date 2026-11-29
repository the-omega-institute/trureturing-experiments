"""三弧等权的五窗共同接触强度与单一汤川顶角对六个夸克味通道的约束。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    root = Path(__file__).resolve().parent
    ring = run_path(str(root/"ch39-full-ring-point-ports.py"))
    cutoff = run_path(str(root/"ch39-equal-arc-cutoffs.py"))
    elimination = run_path(str(root/"ch39-integer-ring-load.py"))
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    # 两端均除以 1000。区间取整向外，保留少量余量。
    limits = {11091:(486,515), 11093:(483,510), 11094:(487,513),
              11095:(491,506), 11096:(494,497)}
    assert limits.keys() == cutoff["WITNESSES"].keys()
    angle_tables = [ring["arc_cosines"](d,max(limits)) for d in (244,724,804)]
    weights = [1+sum(c)/3 for c in zip(*angle_tables,strict=True)]
    reference, eps = arb("11089.75"), arb(".005")
    prefixes = {n:[()] for n in limits}
    floor, feasible = elimination["scaled_floor"], elimination["feasible"]

    def endpoint(t):
        a = (t-reference)*(t+reference)/reference
        total = arb(0)
        entries = {}
        for k,w in enumerate(weights,1):
            total += a*w*k**2/((t-k)*(t+k)*(reference-k)*(reference+k))
            if k in limits:
                entries[k] = (a,total)
        return entries

    for zero in range(11429,11434):
        h = acb.zeta_zero(zero).imag
        lo, hi = h-eps, h+eps
        bands = None
        for k in range(32):
            t = (lo+eps*k/16).union(lo+eps*(k+1)/16)
            c, s, levels = data(modes,t)
            assert not s.contains(0)
            values = [t*(lam-c)/(reference*s) for lam in levels]
            bands = values if bands is None else [a.union(b) for a,b in zip(bands,values,strict=True)]
        low, high = endpoint(lo), endpoint(hi)
        for n in limits:
            strips = [(tuple(floor(x) for x in (band,*low[n])),
                       tuple(-floor(-x) for x in (band,*high[n]))) for band in bands]
            prefixes[n] = [(*p,s) for p in prefixes[n] for s in strips if feasible((*p,s))]
    for n,(low,high) in limits.items():
        assert prefixes[n]
        for prefix in prefixes[n]:
            assert not feasible(prefix,weight_max=(low,1000))
            assert not feasible(prefix,weight_min=(high,1000))
        print(n,"公共权重严格在",low,"/1000 与",high,"/1000 之间")

    yukawa = [arb(c)+arb(0,arb(w)) for c,w in
              zip(physical["CENTERS"][:6],physical["WIDTHS"][:6],strict=True)]
    ordered = [yukawa[i] for i in (0,3,4,1,5,2)]
    assert all(a < b for a,b in zip(ordered[:-1],ordered[1:],strict=True))
    gaps = [(b.lower()/a.upper())**2 for a,b in zip(ordered[:-1],ordered[1:],strict=True)]
    assert min(gaps) > arb("4.47")
    spread = arb(515)/483
    for group,lower in ((yukawa[:3],arb("1.74e10")),(yukawa[3:],arb("9.68e5"))):
        minimum = (group[-1].lower()/group[0].upper())**2/spread
        assert minimum > lower
        print("内部味矩阵所需条件数下界", minimum.str(12))


if __name__ == "__main__":
    verify()
