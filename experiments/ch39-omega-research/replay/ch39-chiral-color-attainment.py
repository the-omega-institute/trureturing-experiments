"""以实际大整数荷见证全格最优值达到，确定全部最优解共有的低色型。"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpq

base = run_path(str(Path(__file__).with_name("ch39-chiral-boundary-color-choice.py")))
graph = base["graph"]
step = 802639664320163114911560013340011821848408767480472282765005544491455800745441780429574763748


def large_gain(row=(step-1,step-1,2-2*step)):
    geo, soft = graph["geo"], graph["soft"]
    pole = soft["pole"]
    degree = Counter(i for u,v,_,_ in geo["edges"] for i in (u,v))
    interior = sorted(set(range(19))-set(graph["boundary_sites"]()))
    gap = (arb(3267)/3268).sqrt()/817
    weights = [arb(gap if i == pole else 18-degree[i]).sqrt() for i in interior]
    identity = acb_mat([[int(i == j) for j in interior] for i in interior])
    geo_phase = {(i,j):geo["unit"](i,j).arg() + (arb.pi() if d == 200 else 0)
                 for i,j,d,_ in geo["edges"] if pole not in (i,j)}
    theta = {d:(1-arb(d)/(2*867)).acos() for d in (244,724,804)}
    gain = arb(0)
    for zero in acb.zeta_zeros(1,14):
        h = zero.imag
        clocks = {d:(theta[d]-theta[244])*h for d in (724,804)}
        delta = arb(23)/25*arb(2)**-20/(h*h+soft["point"]["study"]["offset"])
        edges = []
        for i,j,d,_ in geo["edges"]:
            spoke = pole in (i,j)
            tuned = spoke and (i in soft["star"]["orbit"] or j in soft["star"]["orbit"])
            angle = arb(0) if spoke else geo_phase[i,j]+clocks.get(d,0)
            edges.append((i,j,1-delta if tuned else 1,angle))

        @cache
        def logdet(q):
            lap = acb_mat(19,19)
            for i,j,w,t in edges:
                u = acb(0,q*t).exp()
                lap[i,i] += w
                lap[j,j] += w
                lap[i,j] = -w*u
                lap[j,i] = -w*u.conjugate()
            d = acb_mat([[w*lap[i,j] for j in range(19)] for i,w in zip(interior,weights,strict=True)])
            det = (identity + d*d.conjugate().transpose()).det()
            assert det.real > 0 and det.imag.contains(0)
            return det.real.log()

        def score(row):
            return sum(logdet(abs(q+s*k)) for k in row for q,s in ((1,1),(1,1),(-4,-1),(2,-1)))
        gain += (score(row)-score((-1,-1,2)))/14
    return gain


def verify():
    ctx.prec = 768
    gain = large_gain()
    assert arb(".00848") < gain < arb(".00849")
    n = -16636541558194490407545770140025869588346
    witness = (n-1, -1, 2-n)
    witness_gain = large_gain(witness)
    assert arb(".02863943901073898210418") < witness_gain < arb(".02863943901073898210419")
    slope = witness_gain / (sum(k*k for k in witness)-6)
    assert arb("5.17378542040e-83") < slope < arb("5.17378542041e-83")
    ctx.prec = 256
    scores, ceiling = base["charge_scores"](8)
    def s(row):
        return sum(scores[abs(q+t*k)] for k in row for q,t in ((1,1),(1,1),(-4,-1),(2,-1)))
    low = (-1,-1,2)
    a = s(low)
    small = [(x,y,-x-y) for x in range(-5,6) for y in range(x,6)
             if y <= -x-y and x*x+y*y+(x+y)**2 <= 30]
    assert len(small)==12 and all(sum(k*k for k in r)<30 for r in small)
    # 对任何逃出 63 截断的高端，其他低端配成的两点制备都在 S(a) 以下。
    assert all(a-s(r)>arb(".424") and s(r)+(ceiling-s(r))*30/6144 < a
               for r in small if r!=low)
    size = 6*(step-1)**2
    epsilon = gain*arb(fmpq(24,size-6))
    cutoff = 6 + 24*(ceiling-a)/epsilon
    print("大色型原始增益、满足均方迹制备的严格增益",gain.str(14),epsilon.str(12))
    print("最优高色型的平方范数上界、小色型最少概率",
          cutoff.str(9), fmpq(1)-fmpq(24,6144-6))
    assert cutoff < arb("5.932e189")
    tighter_cutoff = 6 + (ceiling-a)/slope
    assert tighter_cutoff < arb("2.516e83")
    print("单荷固定见证的斜率与最优高型的平方范数上界",
          slope.str(14), tighter_cutoff.str(13))
    assert 2*(6**2+24*(6144+6)) == 295272


if __name__ == "__main__":
    verify()
