"""在全部允许的荷与热时间上隔离前十四枚的最大热占据。"""
from functools import lru_cache
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-fourteen-thermal-occupation.py")))


def verify():
    ctx.prec = 160
    heights = [z.imag for z in acb.zeta_zeros(1,36)]
    split = 14*19
    # 中性荷各高度的热迹之比至少为 4/5，见同谱的星图与扰动证书。
    assert arb(14)/(14+22*arb(4)/5) < arb(".4525")
    for charge in (1,-4,2,-3,6):
        levels = []
        for h in heights:
            eigen = source["shell"]["laplacian"](charge,h).eig(multiple=True)
            assert len(eigen)==19 and all(z.real>0 and z.imag.contains(0) for z in eigen)
            levels.extend(z.real for z in eigen)
        # 对 t>=512，用尾部的一个基态下界其配分函数。
        ground_gap = min(x.lower() for x in levels[:split])-min(x.upper() for x in levels[split:])
        assert ground_gap>0 and split*(-512*ground_gap).exp()<arb(".4525")/(1-arb(".4525"))

        @lru_cache(maxsize=256)
        def sums(t,order=0):
            weights = [(-arb(t)*x).exp() for x in levels]
            values = []
            for k in range(order+1):
                values.append((sum(weights[:split]),sum(weights[split:])))
                if k<order:
                    weights = [w*x for w,x in zip(weights,levels,strict=True)]
            return values

        def exclude(left,right):
            inside = sums(left)[0][0]
            outside = sums(right)[0][1]
            if inside/(inside+outside)<arb(".4525"):
                return
            mid = (left+right)/2
            assert mid!=left and mid!=right
            exclude(left,mid)
            exclude(mid,right)

        if charge!=2:
            exclude(0,512)
            continue
        exclude(0,3)
        exclude(4,512)

        def log_odds_derivatives(left,right):
            lo,hi = sums(right,2),sums(left,2)
            mean,variance = [],[]
            for g in (0,1):
                z,first,second = [lo[k][g].union(hi[k][g]) for k in range(3)]
                mu = first/z
                mean.append(mu)
                variance.append(second/z-mu**2)
            return mean[1]-mean[0],variance[0]-variance[1]

        def concave(left,right):
            if log_odds_derivatives(left,right)[1]<0:
                return
            mid = (left+right)/2
            assert mid!=left and mid!=right
            concave(left,mid)
            concave(mid,right)

        concave(3,4)
        # 两个端点是精确有理数，用字符串传给 Arb。
        left,right = "3.405836519380","3.405836519383"
        assert log_odds_derivatives(left,left)[0]>0 and log_odds_derivatives(right,right)[0]<0
        inside_lo,outside_lo = sums(right)[0]
        inside_hi,outside_hi = sums(left)[0]
        floor = inside_lo/(inside_lo+outside_hi)
        ceiling = inside_hi/(inside_hi+outside_lo)
        assert floor>arb(".452813334469") and ceiling<arb(".452813334472")
        print("唯一取等的荷和热时间，最大占据的严格区间",charge,(left,right),
              (floor.lower().str(15),ceiling.upper().str(15)))


if __name__=="__main__":
    verify()
