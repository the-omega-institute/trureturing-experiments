"""冻结三次振幅与两个常量在接续二十四枚编号上的全物理域比较。"""
from pathlib import Path
from runpy import run_path

from flint import ctx

ROOT = Path(__file__).resolve().parent
TARGETS = tuple(range(2346316,2346363,2))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    poly = load("weak-square-polynomial-degree")
    graph = load("three-ray-chiral-boundary")
    spectrum = load("shell-weak-extra-states")["sector_spectrum"]
    source = load("three-share-common-coupling")["source_coupling"]()
    cmin,cmax = load("weak-high-window")["coupling_interval"]()
    center = (cmin+cmax)/2
    ctx.prec = 384
    def total(n):
        return poly["total"](spectrum(graph,n)[1])
    base = total(poly["SOURCE"])
    forecasts = {n:(source*total(n)/base,source,center) for n in TARGETS}
    classify = load("weyl-shell-ordinary-forward")["classify"]
    data = classify(forecasts,load("three-share-energy-interval"),load("three-share-global-energy"))
    physical = [2346316,2346338,2346352,2346358]
    assert data==([physical,physical,physical],[[2346338,2346358],[],physical],
                  [2346316,2346324,2346338,2346352,2346358])
    print("三次谱权、源常量、中点常量的物理解和高能命中，以及所有高能可行编号",*data,flush=True)


if __name__=="__main__":
    verify()
