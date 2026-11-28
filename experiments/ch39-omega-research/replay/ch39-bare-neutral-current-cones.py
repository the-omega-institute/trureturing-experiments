"""原裸迹费米子制备在全正质量、全类空动量上的中性电流符号。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_poly, ctx

bare = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))
adjacent = bare["sharp"]["adjacent"]
graph = bare["graph"]


def numerators(numbers, spec):
    currents = [Counter(),Counter()]
    for r,w in zip(bare["profiles"],bare["weights"]):
        for out,part in zip(currents,adjacent["ew"]["current_weights"]((r,))):
            for q,c in part.items():
                out[q] += int(49*w)*c
    assert all(sum(row.values()) == 0 for row in currents)
    heights, boundary, _, _, beta = adjacent["three"]["three_height_weights"](graph,numbers)
    denom = arb_poly([1])
    nums = [arb_poly([0]),arb_poly([0])]
    for h,weight in zip(heights,beta):
        for q in sorted(set().union(*currents)):
            if not any(row[q] for row in currents):
                continue
            matrix = graph["laplacian"](q,h)
            if spec == 1:
                rows = acb_mat([[matrix[i,j] for j in range(19)] for i in range(19) if i not in boundary])
                matrix = rows*rows.conjugate().transpose()
            coeff = (-matrix).charpoly().coeffs()
            assert all(c.imag.contains(0) and c.real>0 for c in coeff)
            factor = arb_poly([c.real for c in coeff])
            nums = [n*factor+weight*row[q]*factor.derivative()*denom for n,row in zip(nums,currents)]
            denom *= factor
    # 维数与一阶迹都与荷无关；十九站原谱的二阶迹也与荷无关。
    degree = denom.degree()-(4 if spec==0 else 3)
    assert all(n[j].contains(0) for n in nums for j in range(degree+1,n.degree()+1))
    return [arb_poly([n[j] for j in range(degree+1)]) for n in nums]


def left_bounds(hyper, weak, spec):
    degree = hyper.degree()
    assert weak.degree() == degree
    derivative = hyper*weak.derivative()-hyper.derivative()*weak
    # 两个同次多项式的最高导数交叉项完全抵消。
    assert derivative[2*degree-1].contains(0)
    derivative = arb_poly([derivative[j] for j in range(2*degree-1)])
    signs = [1 if c>0 else -1 if c<0 else 0 for c in derivative.coeffs()]
    assert signs[0]==1 and signs[-1]==-1 and 0 not in signs
    assert sum(a!=b for a,b in zip(signs,signs[1:])) == 1
    lo,hi = (arb(19),arb(20)) if spec==0 else (arb(5998),arb(5999))
    assert derivative(lo)>0>derivative(hi)
    for _ in range(72):
        mid = (lo+hi)/2
        val = derivative(mid)
        assert not val.contains(0)
        if val>0:
            lo=mid
        else:
            hi=mid
    x = lo.union(hi)
    first = -hyper[0]/weak[0]
    last = -hyper[degree]/weak[degree]
    maximum = -hyper(x)/weak(x)
    assert 1<first<last<maximum
    print("谱序、方向比下界与上界、预解参数峰位",spec,first.str(14),maximum.str(14),x.str(14))


def verify():
    ctx.prec = 384
    for shift in (-1,0,1):
        numbers = tuple(n+shift for n in adjacent["three"]["NUMBERS"])
        for spec in (0,1):
            hyper,weak = numerators(numbers,spec)
            sign = 1 if spec==0 else -1
            assert all(sign*c>0 for c in weak.coeffs())
            hyper_sign = -sign if shift<0 else sign
            assert all(hyper_sign*c>0 for c in hyper.coeffs())
            if shift < 0:
                left_bounds(hyper,weak,spec)
            print("位移、谱序、超荷与弱流预解分子符号",shift,spec,hyper_sign,sign)


if __name__ == "__main__":
    verify()
