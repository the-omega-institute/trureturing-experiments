"""完整连续弧上的正标量一圈诱导动能，对六点平方谱力的精确极小极大公式。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

ball = run_path(str(Path(__file__).with_name("ch39-four-ball-six-vacuum.py")))
pair, q = ball["pair"], ball["q"]


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True,radius_text="1e-12")
    forces = [ball["radial_force_and_slope"](parts)[0] for _,parts in rows]
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    phases = [model["phases"](acb.zeta_zero(h).imag) for h in (*heights,35)]
    assert all(v>=-10 for v in model["V"])
    other = []
    for j,charge in enumerate((-4,6,2)):
        levels = [charged["arc"]["light_levels"](model,p,charge=charge,scan=(0,16),
                  heavy_bound=arb(100000)) for p in phases]
        factors = [parts[j][6]**2*parts[j][4] for _,parts in rows]
        ratio = factors[-1]/factors[0]
        # 在单位弧上匀速改变相位，获得任意同秩高模的变分上界。
        phase_speed = max((abs(((phases[5][d]/phases[0][d])**charge).arg())/
                           (model["rho"]*model["theta"](d)).sqrt()).upper() for d in phases[0])
        floor = arb(100000)
        high_ratio = 1+2*phase_speed*(1+10/floor).sqrt()/floor.sqrt()+phase_speed**2/floor
        other.extend((ratio,ratio*high_ratio))
        for rank in range(9):
            relative = ratio*levels[5][rank]/levels[0][rank]
            if j==2 and rank==0:
                strongest = relative
                normalized = [f*table[rank]/a**2 for f,table,a in zip(factors,levels,forces)]
            else:
                other.append(relative)
    assert max(x.upper() for x in other)<strongest
    assert all(a>b for a,b in zip(normalized,normalized[1:]))
    optimum = (normalized[0]-normalized[-1])/(normalized[0]+normalized[-1])
    assert q(".39451")<optimum<q(".39453")
    print("正独立标量一圈动能的六点最小最大相对误差在 39.451% 与 39.453% 之间，由当前塔右下型第一模达到",flush=True)


if __name__=="__main__":
    verify()
