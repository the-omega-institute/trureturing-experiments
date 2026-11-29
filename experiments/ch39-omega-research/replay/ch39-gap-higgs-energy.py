"""同一局部希格斯场产生高低质量时，原弧网的动能下界。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

local = run_path(str(Path(__file__).with_name("ch39-local-color-gap-source.py")))
native = local["native"]
six = native["six"]


def network(grid):
    scale, far = grid
    finite = six["spectrum"].__globals__["finite"]
    model = finite["pencil"].__globals__["model"]
    sizes = {37257:43, 78597:37}
    size = sizes[scale]
    laplacian = arb_mat(size,size)
    next_vertex = len(model["sites"])
    for i,j,length,_ in model["edges"]:
        intervals = finite["steps"](scale,length,length in far)
        chain = [i,*range(next_vertex,next_vertex+len(intervals)-1),j]
        next_vertex += len(intervals)-1
        for a,b,h in zip(chain,chain[1:],intervals):
            k = 1/h
            laplacian[a,a] += k
            laplacian[b,b] += k
            laplacian[a,b] -= k
            laplacian[b,a] -= k
    assert next_vertex == size
    principal = arb_mat([[laplacian[i,j] for j in range(size-1)] for i in range(size-1)])
    green = principal.inv()
    def resistance(i,j):
        if j == size-1:
            return green[i,i]
        return green[i,i]+green[j,j]-2*green[i,j]
    assert (resistance(6,7)-arb(2)/19).contains(0)
    _, mass = finite["pencil"](scale,36,far)
    assert max(laplacian[i,i]/m for i,m in enumerate(mass)) < 2000000
    return (max(resistance(i,j).upper() for i,j in combinations(range(size),2)),
            laplacian[6,6],laplacian[7,7])


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    data = {(g,h):six["spectrum"](g[0],h,g[1]) for g,h in product(small+large,(35,36))}
    means = {g:(sum(v.log() for v in data[g,35][:9])/9).exp() for g in small+large}
    networks = {g:network(g) for g in small+large}
    matrices = {g:local["normalized"](g[0],36,g[1]) for g in small+large}
    costs, constructions = [], []
    for a,b in product(small,large):
        for g,c in ((a,means[b]/means[a]),(b,arb(1))):
            low, ninth = c*data[g,36][0], c*data[g,36][8]
            assert low > arb("1.42") and ninth < arb("10.4") and c*data[g,36][9] > 160000
            delta = (160000-ninth).sqrt()-(arb("1.63")-low).sqrt()
            assert delta > 0
            resistance, d6, d7 = networks[g]
            costs.append(delta**2/resistance)
            limit, = local["site_source"](matrices[g],c,160000,(6,))
            assert limit < arb("160064.1")
            constructions.append(d6*limit+3*d7)
    assert len(costs) == len(constructions) == 64
    assert all(x > 275457 for x in costs)
    assert all(x < 5990355 for x in constructions)
    print("十二张网格上的最大有效电阻上界",max(row[0] for row in networks.values()).str(14))
    print("同塔双质量所需归一弧动能下界",min(x.lower() for x in costs).str(14))
    print("两个内站构造的归一弧动能上界",max(x.upper() for x in constructions).str(14))
    pedestal = arb("0.01")
    assert arb("1.54")*arb("1.0001")+pedestal < arb("1.56")
    assert arb("10.4")+3+pedestal < 16
    # 正的统一基底使所有站点可以做精确基态变换，有限系数足以得到全局极小态。
    maximum_term = 2000000*((arb("160064.1")+pedestal).sqrt()/pedestal.sqrt()-1)
    spread = arb("160064.1")+2*maximum_term/10**11
    assert spread < 160065
    print("平直希格斯下站点二次系数极差/共同四次系数：必要与构造", ">159989.39", spread.upper().str(12))


if __name__ == "__main__":
    verify()
