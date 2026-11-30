"""底本三支的共同阈值背景在九层校准和一圈正动能下能跨多少个真实零点。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb

root = Path(__file__).with_name("ch39-gravity-across-zero-heights.py")
source = run_path(str(root))
six = source["six"]


def verify():
    positions, references, targets = source["geometry"]()
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    g0 = [arb(z) for z in (".467453",".63811","1.0583")]
    log_scale = arb("26.87")
    slopes = [arb(41)/10,-arb(19)/6,arb(-7)]
    scalar = [arb(2)/15,arb(2)/3,arb(1)/3]
    base = [8*arb.pi()**2/g**2-b*log_scale for g,b in zip(g0,slopes)]
    runs = {size:[[] for _ in range(3)] for size in (1,2)}
    poles = []
    for b in range(4,12):
        scale,far = grids[b]
        baseline = six["spectrum"](scale,35,far)
        unit = (sum(z.log() for z in baseline[:9])/9).exp()
        def cost(x):
            return max(arb(0), (1024*x/unit).log()/2)
        costs = [cost(x) for x in positions]
        assert max(costs) < log_scale
        ref = [sum(costs[i] for i in row) for row in references]
        target_costs = [sum(costs[i] for row in targets[h] for i in row) for h in targets]
        for size in (1,2):
            for chosen in combinations(targets,size):
                pooled = sum(target_costs[h-36] for h in chosen)
                for g in [0,1,2,3,b]:
                    exposure = ref[g]+pooled
                    inverse = [(v-d*exposure)/(2*arb.pi()) for v,d in zip(base,scalar)]
                    for channel,value in enumerate(inverse):
                        runs[size][channel].append(value)
                    if size==2:
                        opened = 9*(1+12*size)
                        slope = slopes[1]+scalar[1]*opened
                        poles.append((2*arb.pi()*inverse[1]/slope).exp())
        # 在匹配点与下文的全部候选零点间，每塔恰有九个开启模。
        for row in [*references,*(r for group in targets.values() for r in group)]:
            masses = sorted(((unit/positions[i]).sqrt()/32 for i in row),key=lambda x:x.mid())
            assert masses[8] < min(poles) and masses[9] > 1
    for size in (1,2):
        print("共用高度数、三支逆耦合的范围",size,
              [(min(v).str(10),max(v).str(10)) for v in runs[size]])
    assert all(min(v)>0 for v in runs[1])
    print("两高度弱动能零点与匹配尺度之比",min(poles).str(12),max(poles).str(12))
    assert max(runs[2][1]) < arb("-20.4156")
    assert arb(".41300") < min(poles) and max(poles) < arb(".41745")
    assert len(runs[1][0]) == 8*40 and len(runs[2][0]) == 28*40


if __name__=="__main__":
    verify()
