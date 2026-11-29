"""三类原生弧等权、两端等强时，五个实际零点窗选择的全部有限截止。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


FIRST = 11090
LAST = 20000
WITNESSES = {
    11091: (3265961,".02679",".5032",(2,6,1,5,4)),
    11093: (1765516,".01457",".4935",(2,5,1,5,0)),
    11094: (447826,".00385",".4992",(2,6,1,5,0)),
    11095: (81079,".00086",".4979",(2,5,1,5,0)),
    11096: (55042,".00064222",".494966",(2,5,1,5,0)),
}


def cumulative(t, ref, cosines):
    a = (t-ref)*(t+ref)/ref
    totals = [arb(0),arb(0)]
    table = [[],[]]
    for k,c in enumerate(cosines,1):
        term = a*k**2/((t-k)*(t+k)*(ref-k)*(ref+k))
        for i, weight in enumerate((1+c,1-c)):
            totals[i] += weight*term
            if k >= FIRST:
                table[i].append(totals[i])
    tail = 2*a/(LAST*(1-(arb(11092)/LAST)**2)**2)
    return a, table, arb(0).union(tail)


def coefficient(row, i, first, last):
    _, table, tail = row
    value = table[i][first-FIRST]
    if last is None:
        return value+tail
    return value.union(table[i][last-FIRST])


def permitted_cutoffs(windows, i, floor, feasible):
    def possible(low, high):
        branches = [()]
        for bands, start, end in windows:
            l = coefficient(start,i,low,high)
            u = coefficient(end,i,low,high)
            strips = [(tuple(floor(x) for x in (y,start[0],l)),
                       tuple(-floor(-x) for x in (y,end[0],u))) for y in bands]
            branches = [(*p,s) for p in branches for s in strips if feasible((*p,s))]
            if not branches:
                return False
        return True

    def visit(low, high):
        if not possible(low, high):
            return []
        if low == high:
            return [low]
        middle = (low+high)//2
        return visit(low,middle) + visit(middle+1,high)

    # 从第 11093 模起，每次增加一项对该固定端点系数的影响同号。
    assert not possible(LAST,None)
    return visit(11090,11090) + visit(11091,11091) + visit(11092,LAST)


def verify():
    root = Path(__file__).resolve().parent
    waves = run_path(str(root/"ch39-full-ring-point-ports.py"))
    elimination = run_path(str(root/"ch39-integer-ring-load.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    ref, eps = arb("11089.75"), arb(".005")
    centers = {n: acb.zeta_zero(n).imag for n in range(11428,11435)}
    angles = [waves["arc_cosines"](d,LAST) for d in (244,724,804)]
    cosines = [sum(triple)/3 for triple in zip(*angles,strict=True)]
    assert all(-1 < c < 1 for c in cosines)

    def levels(t):
        c, s, labels = data(modes,t)
        assert not s.contains(0)
        return [(v-c)/s for v in labels]

    windows = []
    for n in range(11429,11434):
        h = centers[n]
        lo, hi = h-eps,h+eps
        bands = None
        for k in range(32):
            t = (lo+eps*k/16).union(lo+eps*(k+1)/16)
            values = levels(t)
            if n == 11431:
                assert all(v<0 for v in values)
            if n == 11432:
                assert all(v>0 for v in values)
            scaled = [t*x/ref for x in values]
            bands = scaled if bands is None else [a.union(b) for a,b in zip(bands,scaled,strict=True)]
        windows.append((bands,cumulative(lo,ref,cosines),cumulative(hi,ref,cosines)))
    assert 11089 < centers[11431]-eps and centers[11432]+eps < 11091
    for i, wanted in enumerate((list(WITNESSES),[])):
        result = permitted_cutoffs(windows,i,elimination["scaled_floor"],elimination["feasible"])
        assert result == wanted
        print(("同号","反号")[i],"允许的有限截止", result)

    for cutoff,(spring,mass,scale,labels) in WITNESSES.items():
        weights = [arb(scale)*(1+c) for c in cosines[:cutoff]]
        def reaction(t):
            return (spring/t-arb(mass)*t +
                    sum(w*t/((t-k)*(t+k)) for k,w in enumerate(weights,1)))
        for n, label in enumerate(labels,11429):
            lo, hi = centers[n]-eps, centers[n]+eps
            assert (reaction(lo)-levels(lo)[label])*(reaction(hi)-levels(hi)[label]) < 0
        for n in (11428,11434):
            lo, hi = centers[n]-eps, centers[n]+eps
            assert lo.floor().unique_fmpz() == hi.floor().unique_fmpz() is not None
            points = [lo+eps*k/8 for k in range(17)]
            values = [reaction(t) for t in points]
            for k in range(16):
                x = values[k].union(values[k+1])
                assert all(not x.overlaps(l) for l in levels(points[k].union(points[k+1])))
        print(cutoff,"见证命中五窗，两个相邻窗排除")


if __name__ == "__main__":
    verify()
