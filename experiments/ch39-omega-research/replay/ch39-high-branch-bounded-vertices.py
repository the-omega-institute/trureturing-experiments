"""逐荷弧谱的高能匹配在任意范数受限的重段汤川反馈下的检验。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent
exclusions = run_path(str(root/"ch39-light-yukawa-high-exclusions.py"))
heavy = run_path(str(root/"ch39-heavy-yukawa-operator-bound.py"))
light, charged, q = exclusions["light"], exclusions["charged"], exclusions["q"]


def existence(tables, cap):
    bounds = [(q("-.445"),q("-.417")), (q("28.2"),q("29.05"))]
    rows = [(-51,146,-95),(126,-1855,1729)]
    for axis, integers in enumerate(rows):
        coeff = tuple(Fraction(i,1000) for i in integers)
        trace = heavy["trace_bounds"](cap, coeff)
        row = tuple(q(i) for i in coeff)
        if axis == 0:
            whole = [lo.union(hi) for lo,hi in bounds]
            light["projected"](tables,*whole,row,2048,heavy_rows=trace)
        margins = []
        for sign,boundary in zip((-1,1),bounds[axis]):
            lo,hi = bounds[1-axis]
            pieces = 8 if axis == 0 else 16
            for i in range(pieces):
                side = (lo+(hi-lo)*i/pieces).union(lo+(hi-lo)*(i+1)/pieces)
                w,ell = (boundary,side) if axis == 0 else (side,boundary)
                value = light["projected"](tables,w,ell,row,2048,heavy_rows=trace)
                margins.append((sign*value).lower())
        print("第36枚边界的最小有向余量",axis,float(min(margins)),flush=True)
        assert min(margins) > 0


def verify():
    model, _, _ = charged["equal"]["shell"]()
    reference = charged["spectra"](model,35)
    cap = q(4)
    trace = heavy["trace_bounds"](cap,(1,-3,2))
    for h in range(36,68):
        target = charged["spectra"](model,h)
        tables = [a+12*b for a,b in zip(reference,target)]
        if h == 36:
            existence(tables,q(2))
        else:
            lower = exclusions["exclude"](tables,heavy_rows=trace,margin=q(".01"))
            print(h,"重段反馈后整窗的投影下界",float(lower),flush=True)


if __name__ == "__main__":
    verify()
