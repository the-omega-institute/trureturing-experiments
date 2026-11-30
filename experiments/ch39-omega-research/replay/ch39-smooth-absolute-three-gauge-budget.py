"""在共同减法点的欧氏平滑处方中检验跨高度背景的三支动能。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
source = run_path(str(root/"ch39-gravity-across-zero-heights.py"))
kernel = run_path(str(root/"ch39-finite-color-gravity-dirac.py"))["scalar"]


def verify():
    positions, references, targets = source["geometry"]()
    six = source["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    couplings = [arb(".467453"),arb(".63811"),arb("1.0583")]
    slopes = [arb(41)/10,-arb(19)/6,arb(-7)]
    scalar = [arb(2)/15,arb(2)/3,arb(1)/3]
    log_scale = arb("26.87")
    q0 = 1024*(-2*log_scale).exp()
    units = {}
    for b in range(4,12):
        scale,far = grids[b]
        baseline=six["spectrum"](scale,35,far)
        units[b]=(sum(x.log() for x in baseline[:9])/9).exp()
    ctx.prec=384
    widths = {b:[x/unit for x in positions] for b,unit in units.items()}
    bases = {b:[kernel(q0,x) for x in xs] for b,xs in widths.items()}
    ratios = [arb(".75"),arb(".85"),arb(1)]
    for ratio in ratios:
        readings = {n:[[] for _ in range(3)] for n in (1,2,3)}
        for b in range(4,12):
            costs = [kernel(1024*ratio**2,x)-v for x,v in zip(widths[b],bases[b])]
            assert min(costs)>0
            ref=[sum(costs[i] for i in row) for row in references]
            pool=[sum(costs[i] for row in rows for i in row) for rows in targets.values()]
            for n,channels in readings.items():
                for chosen in combinations(pool,n):
                    added=sum(chosen)
                    for g in [0,1,2,3,b]:
                        exposure=added+ref[g]
                        for channel in range(3):
                            inverse=(8*arb.pi()**2/couplings[channel]**2
                                     - slopes[channel]*(log_scale+ratio.log())
                                     - scalar[channel]*exposure)/(2*arb.pi())
                            channels[channel].append(inverse)
        if ratio < 1:
            weak = readings[3][1]
            if ratio < arb(".8"):
                assert min(weak)>arb("1.7220")
            else:
                assert max(weak)<arb("-1.7149")
            print("三个高度、相对能标、弱逆耦合范围",ratio.str(6),min(weak).str(9),max(weak).str(9))
            continue
        assert min(readings[2][1]) > arb("9.6098") and max(readings[3][1]) < arb("-6.7391")
        assert all(min(channel)>0 for channel in readings[1]+readings[2])
        for n,channels in readings.items():
            print("平滑核、相对匹配能标、高度数、三支范围",ratio.str(4),n,
                  [(min(row).str(10),max(row).str(10)) for row in channels])


if __name__=="__main__":
    verify()
