"""认证相邻两枚真实正零点上同站幂荷 1..16 的完整 Schur 惯性和稳定半宽。"""
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
family = run_path(str(ROOT/"ch39-index16-joint-gauge-certificate.py"))
closed, replay = family["closed"], family["replay"]
acb, arb, ctx = (family[k] for k in ("acb","arb","ctx"))


def verify():
    ctx.prec = 128
    edges,sites = closed["paths"]()
    max_address = [max(abs(p)+abs(q) for (x,j),(p,q) in edges.items() if j==direction)
                   for direction in range(5)]
    assert max_address == [3,3,2,2,5]
    base,error,coeff = closed["base_candidate"](sites)
    inertia = closed["prior"]["inertia_gap"]
    free,gap = inertia(base)
    assert free == [518,518] and gap > error
    centers = []
    for n in (48067,48068):
        zero = acb.zeta_zero(n)
        assert zero.real == arb(1)/2
        centers.append([acb(0,t).exp().arg() for t in replay["frozen"]["angles"](zero.imag)])
    spectra = [[],[]]
    width_ticks = [[],[]]
    for charge in range(1,17):
        for i,(a,b) in enumerate(centers):
            mat = replay["actual_matrix"](base,coeff,edges,sites,charge*a,charge*b)
            counts,gap = inertia(mat)
            lower = (gap-error).lower()
            assert lower > 0 and sum(counts)==1036
            width = family["certified_width"](lower,charge,arb(".006"))
            spectra[i].append(counts[0]-free[0])
            width_ticks[i].append(width)
            print(48067+i,charge,"负正惯性",counts,"指数",spectra[i][-1],
                  "严格隙下界",lower.str(12),"宽度(10^-8)",width,flush=True)
    by_center = [[k for k,v in enumerate(levels,1) if v==3] for levels in spectra]
    shared = sorted(set(by_center[0]) & set(by_center[1]))
    assert spectra == [[0]*13+[1,1,3], [0]*13+[1,2,3]]
    assert shared == [16] and by_center == [[16],[16]]
    assert [min(w) for w in width_ticks] == [221,2082]
    print("逐中心净三荷",by_center,"同时净三的最小正整数荷",shared[0],
          "全表共同有效的逐中心半宽(10^-8)",[min(w) for w in width_ticks],flush=True)


if __name__=="__main__":
    verify()
