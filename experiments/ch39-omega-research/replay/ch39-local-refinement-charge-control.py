"""原壳外站的刚度对角读数选中对应质量块，计算热误选与全动量色差界。"""
from pathlib import Path
from runpy import run_path

from flint import arb

root = Path(__file__).resolve().parent
geometry = run_path(str(root/"ch39-gravity-across-zero-heights.py"))
pencils = run_path(str(root/"ch39-rh-color-upper-density.py"))


def verify():
    positions, references, targets = geometry["geometry"]()
    six = geometry["six"]
    grids = six["grids"](37257,(632,804)) + six["grids"](78597,(632,724,804))
    signals = []
    codes = []
    margins = []
    incident = {length for i,j,length,_ in pencils["model"]["edges"] if 0 in (i,j)}
    assert {632,724,804} <= incident
    for scale, far in grids:
        matrix, mass = pencils["finite"]["pencil"](scale,35,far)
        assert mass[0] == 1 and matrix[0,0].imag.is_zero()
        signals.append(matrix[0,0].real)
        first = {edge:pencils["finite"]["steps"](scale,edge,edge in far)[0]
                 for edge in (632,724,804)}
        cuts = (arb(1)/5, arb(1)/2)
        code = (int(first[632] > cuts[1]),sum(first[724] > t for t in cuts),
                int(first[804] > cuts[1]))
        codes.append(code)
        margins.extend(abs(first[edge]-t) for edge in first
                       for t in (cuts if edge==724 else cuts[1:]))
    gap = min(abs(a-b) for i,a in enumerate(signals) for b in signals[:i])
    assert arb(".27955662") < gap < arb(".27955663")
    beta = arb(320)
    pmax = arb(0)
    for i,a in enumerate(signals):
        odds = sum((-beta*(a-b)**2).exp() for j,b in enumerate(signals) if i!=j)
        pmax = max(pmax,odds/(1+odds))
    deviation = arb(0)
    for h, row in targets.items():
        for ref, target in zip(references, row):
            base = sorted((positions[j] for j in ref),key=lambda v:v.mid())
            live = sorted((positions[j] for j in target),key=lambda v:v.mid())
            deviation = max(deviation,sum(abs((x/y).log()) for x,y in zip(base,live))/2)
    error = 4*pmax*deviation
    print("十二网格最小外站读数差、平方能隙",gap.str(12),(gap**2).str(12))
    print("逆温320的最大误选概率、单网格对数漂移和的一半、全动量跨壳误差界",
          pmax.str(13),deviation.str(13),error.str(13))
    assert pmax < arb("1.377e-11") and error < arb("4.555e-11")
    assert len(set(codes)) == 12 and min(margins) > arb(".03477")
    for base in codes:
        distances = [sum(a!=b for a,b in zip(base,other)) for other in codes]
        assert [distances.count(d) for d in range(4)] == [1,4,5,2]
    print("首段长度到门槛的最小余量", min(margins).str(13))


if __name__ == "__main__":
    verify()
