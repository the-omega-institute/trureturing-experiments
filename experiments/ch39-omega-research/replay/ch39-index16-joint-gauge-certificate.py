"""核验共同壳钟上的严格闭合单线，给出荷一与荷十六同时稳定的相位方盒。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
replay = run_path(str(ROOT/"ch39-index-clock-holdout-reveal.py"))
closed = replay["closed"]
acb, arb, ctx = (replay[k] for k in ("acb","arb","ctx"))


def certified_width(gap, charge, outer):
    # 在每步最大地址范数 3,3,2,2,5 的界上，取 10^-8 弧度的整数倍。
    safe = min(outer, gap/(30*charge)).lower()
    ticks = int((safe*10**8).floor().unique_fmpz())-1
    width = arb(ticks)/10**8
    assert width > 0 and width < outer and 30*charge*width < gap
    return ticks


def verify():
    ctx.prec = 128
    edges, sites = closed["paths"]()
    limits = [max(abs(p)+abs(q) for (x,j),(p,q) in edges.items() if j==direction)
              for direction in range(5)]
    assert limits == [3,3,2,2,5]
    base, error, coeff = closed["base_candidate"](sites)
    inertia = closed["prior"]["inertia_gap"]
    free, gap = inertia(base)
    assert free == [518,518] and gap > error
    print("自由负正惯性、近似逆误差上界", free, error.upper().str(12), flush=True)
    radii, boxes = [], []
    for n in (48067,48068):
        z = acb.zeta_zero(n)
        assert z.real == arb(1)/2
        raw = replay["frozen"]["angles"](z.imag)
        a,b = [acb(0,v).exp().arg() for v in raw]
        print(n, "实际高度和两角", *(v.str(17) for v in (z.imag,a,b)), flush=True)
        ticks = []
        for k, target in ((1,0),(16,3)):
            m = replay["actual_matrix"](base,coeff,edges,sites,k*a,k*b)
            counts, gap = inertia(m)
            true_gap = (gap-error).lower()
            assert counts[0]-free[0] == target and true_gap > 0
            t = certified_width(true_gap,k,arb(".006"))
            ticks.append(t)
            print(n,"荷",k,"Schur负正惯性",counts,"全格指数", target,
                  "Schur严格隙 >",true_gap.str(12),"角半宽(10^-8弧度)",t,flush=True)
        r = arb(min(ticks))/10**8
        radii.append(r)
        boxes.extend([((a,b),r),((-a,-b),r)])
    for (a,r),(b,s) in combinations(boxes,2):
        assert max(abs(acb(0,x-y).exp().arg()) for x,y in zip(a,b)) > r+s
    density = 2*sum(r*r for r in radii)/arb.pi()**2
    print("各自联合方盒半宽", [r.str(15) for r in radii],
          "四盒归一面积",density.str(16), flush=True)


if __name__ == "__main__":
    verify()
