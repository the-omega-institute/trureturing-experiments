"""固定归一四维欧氏动量球的体积测度后，六个匹配值同时局部稳定所需的最低势次数。"""
from math import comb, prod
from pathlib import Path
from runpy import run_path

from flint import arb

pair = run_path(str(Path(__file__).with_name("ch39-common-quadratic-vacuum.py")))
q = pair["q"]
cutoff = arb(1024)
order = 12
nodes = [arb.legendre_p_root(order,k,weight=True) for k in range(order)]


def radial_force_and_slope(parts):
    force, slope = arb(0),arb(0)
    for ref,cur,floor,trace_sum,scale,dim,b,db in parts:
        limit = cutoff/scale
        left = arb(0)
        integral = arb(0)
        while left < limit.mid():
            right = min(limit.mid(),(left+(floor+left)/2).mid())
            span = right-left
            half = span/2
            center = (left+right)/2
            panel = arb(0)
            for x,weight in nodes:
                u = center+half*x
                panel += weight*u*u*(cur(u)-ref(u))
            # 对 u²/(λ+u) 的 2n 阶导数使用完整正谱的零动量逆迹上界。
            error = trace_sum*span**(2*order+1)/(
                (floor+left)**(2*order-2)*(2*order+1)*comb(2*order,order)**2)
            integral += half*panel+arb(0,error.upper())
            left = right
        endpoint,_ = pair["narrow_pair"](ref,cur,floor,trace_sum,limit.lower(),limit.upper(),False)
        integral += (limit-limit.mid())*limit**2*endpoint
        weight = 4*dim/cutoff**2
        force += weight*b*scale**2*integral
        slope += weight*((db+4*b*b)*scale**2*integral-2*b*b*cutoff**3*endpoint/scale)
    return force,slope


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True)
    width = q(".025")
    z = [(w+q(".423"))/width for w,_ in rows]
    assert all(a<b for a,b in zip(z,z[1:]))
    forces,slopes = zip(*(radial_force_and_slope(parts) for _,parts in rows))
    product_prime = [prod(x-y for j,y in enumerate(z) if i!=j) for i,x in enumerate(z)]
    for i,h in enumerate(heights):
        # 五次插值多项式在节点的导数，由重心权重计算。
        derivative = sum((forces[j]-forces[i])*product_prime[i]/((z[i]-y)*product_prime[j])
                         for j,y in enumerate(z) if i!=j)
        base_curvature = derivative/width-slopes[i]
        if i in (0,5):
            assert base_curvature < q("-.01"), (h,base_curvature)
        correction = q(".00025")+q(".001")*z[i]
        curvature = base_curvature+product_prime[i]*correction/width
        assert curvature > q(".003"), (h,curvature)
        print(h,"六次裸势的总曲率",base_curvature.str(6),
              "八次裸势的总曲率",curvature.str(6),flush=True)


if __name__=="__main__":
    verify()
