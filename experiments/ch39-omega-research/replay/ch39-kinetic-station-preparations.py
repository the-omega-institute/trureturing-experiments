"""共同站点制备的完整正标量圈动能，对六个真实根平方谱力的极小极大误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

here = Path(__file__).parent
ball = run_path(str(here/"ch39-four-ball-six-vacuum.py"))
inertia = run_path(str(here/"ch39-refined-first-mass.py"))["negative_inertia"]
pair, q = ball["pair"],ball["q"]


def stiffness(model,phases,charge):
    n = len(model["V"])
    m = acb_mat(n,n)
    for i,potential in enumerate(model["V"]):
        m[i,i] = potential
    for i,j,d,u in model["edges"]:
        m[i,i] += 1
        m[j,j] += 1
        m[i,j] = -(u*phases.get(d,1))**charge
        m[j,i] = m[i,j].conjugate()
    return m


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True,radius_text="1e-12")
    forces,slopes = zip(*(ball["radial_force_and_slope"](parts) for _,parts in rows))
    model = pair["charged"]["equal"]["shell"]()[0]
    weights = (241890,138429,-592270,0,0,27415)
    for j,charge in enumerate((-4,6,2)):
        normalized = []
        factors = []
        for h,(_,parts),a in zip(heights,rows,forces):
            _,_,_,_,scale,_,b,_ = parts[j]
            phases = model["phases"](acb.zeta_zero(h).imag)
            factors.append(b*b*scale/a**2)
            normalized.append(stiffness(model,phases,charge)*factors[-1])
        dual = sum((y*M for y,M in zip(weights,normalized)),acb_mat(19,19))
        assert inertia(dual,[1]*19,arb(0))==0
        assert sum(y*f for y,f in zip(weights,factors))>0
    # 当前右下型的一组共同站点复振幅；整体尺度在首末误差之间另行取最优。
    entries = [(1000000000,0),(927941548,28396341),(927941548,28396341),
               (1000000000,0),(1000000000,0),(927941548,28396341),
               (963562117,59740693),(963562117,59740693),(963562117,59740693),
               (6985,383),(6989,111),(5017,218),(5017,218),(6989,111),(6777,207),
               (6985,383),(6985,383),(6989,111),(5017,218)]
    v = acb_mat([[acb(r,i)/1000000000] for r,i in entries])
    values = [(v.conjugate().transpose()*M*v)[0,0].real for M in normalized]
    low = min(t.lower() for t in values)
    high = max(t.upper() for t in values)
    lower = -arb(sum(weights))/sum(map(abs,weights))
    upper = (high-low)/(high+low)
    assert q(".18453")<lower<upper<q(".18455"), (lower,upper)
    print("有限能量站点制备的六点最优最大平方谱力误差在 18.453% 与 18.455% 之间",flush=True)
    for h,(w,parts),a,r in zip(heights,rows,forces,slopes):
        loop_speed = -8/(1+4*w)
        fisher_speed = max((db/b+max(arb(0),2*b)).upper() for _,_,_,_,_,_,b,db in parts)
        loop_deficit = r-a*loop_speed
        fisher_deficit = r-a*fisher_speed
        assert loop_deficit>q(".091") and fisher_deficit>q(".070")
        assert loop_deficit/a**2>1010 and fisher_deficit/a**2>649
        assert 2*fisher_deficit/a>q("20.6")
        print(h,"独立标量圈和 Fisher 动能的驻点曲率负缺口分别超过",
              loop_deficit.lower().str(6),fisher_deficit.lower().str(6),flush=True)


if __name__=="__main__":
    verify()
