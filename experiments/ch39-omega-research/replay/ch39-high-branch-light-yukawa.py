"""原逐荷高能分支在加入九个标准模型汤川本征值后的存在性。"""
from pathlib import Path
from runpy import run_path

from flint import arb

charged = run_path(str(Path(__file__).with_name("ch39-continuum-charged-running.py")))
flow = charged["flow"]
q, pi = charged["q"], flow["pi"]


def projected(tables, w, ell, row, steps, *, heavy_rows=None):
    shifts = flow["mass_shifts"](w)
    value = flow["dot"](row, flow["source"])-flow["dot"](row,flow["sm"]["BETA"])*ell/(2*pi)
    for logs, shift, (beta, _) in zip(tables, shifts, flow["species"]):
        assert max(v.upper() for v in logs)+shift < 0
        value += flow["dot"](row,beta)*(sum(logs)+len(logs)*shift)/(2*pi)
    corr = flow["evolve"]((tables[0],charged["high"]), w, ell, True, steps,
                          heavy_span=6, heavy_projection=row, species_light=tables,
                          split_down=True, reset_light_projection=False, heavy_yukawa_rows=heavy_rows)
    return value+corr[3]


def verify():
    model, _, _ = charged["equal"]["shell"]()
    r,t = (charged["spectra"](model,h) for h in (35,36))
    tables = [a+12*b for a,b in zip(r,t)]
    rows = [(q("-.051"),q(".146"),q("-.095")), (q(".126"),q("-1.855"),q("1.729"))]
    bounds = [(q("-.435"),q("-.427")), (q("28.51"),q("28.76"))]
    whole = [lo.union(hi) for lo,hi in bounds]
    projected(tables, *whole, rows[0], 4096)
    assert rows[0][0]*rows[1][2]-rows[0][2]*rows[1][0] < 0
    for axis,row in enumerate(rows):
        margins = []
        for sign, boundary in zip((-1,1),bounds[axis]):
            lo,hi = bounds[1-axis]
            pieces = 2 if axis == 0 else 8
            for j in range(pieces):
                side = (lo+(hi-lo)*j/pieces).union(lo+(hi-lo)*(j+1)/pieces)
                w,ell = (boundary,side) if axis == 0 else (side,boundary)
                value = sign*projected(tables,w,ell,row,4096)
                margins.append(value.lower())
        print(axis,"各面区间的最小有向余量",float(min(margins)),flush=True)
        assert min(margins) > 0


if __name__ == "__main__":
    verify()
