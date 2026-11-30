"""统一的正物质背景从绝对跨壳差中消去后，检验匹配尺度邻域的规范统一误差。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
source = run_path(str(root/"ch39-monotone-color-matter.py"))
kernel = run_path(str(root/"ch39-finite-color-gravity-dirac.py"))["scalar"]


def verify():
    source["source"]["native"]["refresh_geometry"]()
    six=source["source"]["six"]
    grids=six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    baseline=[six["spectrum"](scale,35,far) for scale,far in grids]
    units=[(sum(z.log() for z in row[:9])/9).exp() for row in baseline]
    ctx.prec=320
    q0=1024*(-arb("53.74")).exp()
    divisions=512
    qs=[256*(arb(16).log()*i/divisions).exp() for i in range(divisions+1)]
    gap=None
    matching=[]
    for b in range(4,12):
        comparison = [b,0,1,2,3]
        widths=[[units[g]/(z*units[b]) for z in baseline[g]] for g in comparison]
        initial=[sum(kernel(q0,x) for x in row) for row in widths]
        for i,q in enumerate(qs):
            values=[sum(kernel(q,x) for x in row)-v for row,v in zip(widths,initial)]
            gaps=[v-values[0] for v in values[1:]]
            point=min(gaps)
            gap=point if gap is None else min(gap,point)
            if 2*i==divisions:
                matching.extend(gaps)
    # 每个标量核关于 log(q) 的二阶导数不超过 1/8。
    lower=gap-(43+37)*(arb(16).log()/divisions)**2/64
    assert lower>arb(".00010") and min(matching)>arb(".00060911")
    print("整个半倍至双倍匹配窗内的差下界、匹配处32差范围",lower.str(12),
          min(matching).str(12),max(matching).str(12))
    print("三支逆耦合最大统一误差下界：窗内、匹配处",
          (lower/(15*arb.pi())).str(12),(min(matching)/(15*arb.pi())).str(12))


if __name__=="__main__":
    verify()
