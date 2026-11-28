"""三代外尔加单个希格斯的规范交换代数对十九个壳能级的限制。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def spectrum_radius(levels):
    radii = []
    achievable = []
    for cuts in combinations(range(1,len(levels)),6):
        ends = (0,*cuts,len(levels))
        cost = None
        wide = 0
        admissible = True
        for i,j in zip(ends,ends[1:]):
            span = (levels[j-1][0]-levels[i][0])/2
            cost = span if cost is None else cost.max(span)
            colours = [sum(row[1]==k for row in levels[i:j]) for k in (1,2)]
            wide += max(colours)>1
            admissible &= max(colours)<=3
        radii.append(cost)
        if admissible and wide<=3:
            achievable.append((cost,cuts))
    assert achievable
    # 每个候选值的独立区间同时给出有限最小值的上下界。
    lower = min(x.lower() for x in radii)
    _,cuts = min(achievable,key=lambda row:float(row[0].mid()))
    upper = next(cost.upper() for cost,bounds in achievable if bounds==cuts)
    window = lower.union(upper)
    active = [(i+1,j+1) for i,j in combinations(range(len(levels)),2)
              if ((levels[j][0]-levels[i][0])/2).overlaps(window)]
    assert len(active)==1 and lower>0
    return lower,upper,cuts,active[0]


def verify():
    graph = load("three-ray-chiral-boundary")
    shell = load("shell-cycle-weak-transfer")
    extra = load("shell-weak-extra-states")
    ctx.prec = 320
    shell["shell_projection"](graph)
    for number in (2345698,2346180,2346228):
        _,all_levels = extra["sector_spectrum"](graph,number)
        levels = sorted(((e,k,j) for (k,j),e in all_levels.items() if k),
                        key=lambda row:float(row[0].mid()))
        sorted_all = sorted(all_levels.values(),key=lambda e:float(e.mid()))
        assert all(x<y for x,y in zip(sorted_all,sorted_all[1:]))
        assert [sum(row[1]==k for row in levels) for k in (1,2)]==[6,6]
        lo,hi,cuts,pair = spectrum_radius(levels)
        expected = {2345698:"0.04507309",2346180:"0.05013424",2346228:"0.07206572"}
        assert abs(lo-arb(expected[number]))<arb("3e-9") and hi-lo<arb("1e-12")
        assert pair==((9,10) if number==2346228 else (11,12))
        print("零点、七中心半径下界、带多重态正交嵌入的上界、下界平方、分组断点及控制谱隙的排名",
              number,lo.str(13),hi.str(13),(lo*lo).str(13),cuts,pair,flush=True)


if __name__=="__main__":
    verify()
