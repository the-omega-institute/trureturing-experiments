"""七个稳健双钟方窗，将三份正背景不可兼顾的有限证书推进到高零点。"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb

study = run_path(str(Path(__file__).with_name("ch39-clock-background-holdout.py")))
six = study["six"]
finite = six["spectrum"].__globals__["finite"]
normalized = six["spectrum"].__globals__["normalized_stiffness"]
model = finite["pencil"].__globals__["model"]
delta = arb(1)/10**8


def clock_links(g):
    size, links = 19, []
    for i,j,kind,_ in model["edges"]:
        extra = len(finite["steps"](g[0],kind,kind in g[1])) - 1
        if kind in (724,804):
            assert extra > 0
            links.append((i,size))
        size += extra
    assert len(links) == 12
    return links


def verify():
    study["source"]["native"]["refresh_geometry"]()
    nodes = sorted(set().union(*study["conflicts"]))
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    clocks = {h:study["phase"](acb.zeta_zero(h).imag) for h in nodes}
    for a,b in combinations(nodes,2):
        assert any(abs(clocks[a][q]-clocks[b][q]) > 2*delta for q in (724,804))
    ticks = study["ticks"]
    events = defaultdict(list)
    loss, max_lipschitz = 0, arb(0)
    for g in grids:
        ref = six["spectrum"](g[0],35,g[1])
        unit = (sum(v.log() for v in ref[:9])/9).exp()
        baseline = [(study["source"]["downward"](v/unit),study["source"]["downward"](unit/v))
                    for v in ref]
        loss += sum(ticks**2-width*rate for rate,width in baseline)
        links = clock_links(g)
        for h in nodes:
            H = normalized(g[0],h,g[1])/unit
            green = H.inv()
            lipschitz = sum(2*abs(H[i,j])*(green[i,i].real*green[j,j].real).sqrt()
                            for i,j in links)
            assert lipschitz < 100
            max_lipschitz = max(max_lipschitz,lipschitz.upper())
            row = six["spectrum"](g[0],h,g[1])
            v = [z/unit for z in row]
            approx = [(study["source"]["downward"](z),study["source"]["downward"](1/z)) for z in v]
            loss += sum(ticks**2-end*rate for rate,end in approx)
            # 先记录中心密度，最后统一减去相位形变的包络误差。
            for sign, samples in ((1,approx),(-1,baseline)):
                for rate,end in samples:
                    events[end].append((h,g,sign*rate))
    states = {h:{g:0 for g in grids} for h in nodes}
    areas = [0]*len(study["conflicts"])
    last = max(events)
    for end in sorted([0,*events],reverse=True):
        top = {h:max(0,max(row.values())) for h,row in states.items()}
        for i,edge in enumerate(study["conflicts"]):
            areas[i] += (last-end)*max(top[h] for h in edge)
        for h,g,rate in events.get(end,[]):
            states[h][g] += rate
        last = end
    # 对固定的每个冲突，在每个方窗内任取一个高度。
    def lower(edge,area):
        error = len(edge)*2*(4*43+8*37)*max_lipschitz*delta
        return arb(area-loss)/ticks**2 - error
    robust = [lower(e,a) for e,a in zip(study["conflicts"],areas)]
    assert max_lipschitz < arb("51.520") and min(robust) > arb("1.00309")
    density = (delta/arb.pi())**2
    assert density > arb("1.0132e-17")
    print("中心形变相对界的系数、所有冲突的稳健最低色权",max_lipschitz.str(12),min(robust).str(12))
    print("RH 双钟等分布下三背景模型漏过的正零点自然下密度",density.str(12))


if __name__ == "__main__":
    verify()
