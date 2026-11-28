"""四个实际高度的软辐边矩抵消与所有正热时间、正预解式的规范迹障碍。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

order=run_path(str(Path(__file__).with_name("ch39-charged-weyl-spectral-order.py")))
NODES=(1500028,2346292,2346312,4000011)


def positive_half(terms,split,radius):
    # 对每个截断平方项分别取最坏的折点和系数，得到 Weyl 误差下的下包络。
    knots=sorted(((level+radius).upper() if weight>0 else (level-radius).lower(),
                  weight.lower()) for level,weight in terms)
    left,curvature=knots[0]
    assert curvature>0 and left<split<knots[-1][0]
    value=half_slope=arb(0)
    for count,(right,increment) in enumerate(knots[1:],1):
        width=min(right,split)-left
        assert width>0
        endpoint=value+width*(2*half_slope+width*curvature)
        assert endpoint>arb("3e-8")
        if curvature>0:
            vertex=-half_slope/curvature
            if not (vertex<=0 or vertex>=width):
                assert value-half_slope**2/curvature>arb("3e-8")
        elif not curvature<=0:
            raise ArithmeticError("无法判定分段二次函数的凹凸性")
        if right>=split:
            return count
        value,half_slope=endpoint,half_slope+width*curvature
        left,curvature=right,curvature+increment
    raise AssertionError("分段未覆盖分界点")


def four_height_weights():
    graph=order["graph"]
    heights=[acb.zeta_zero(n).imag for n in NODES]
    offset=graph["soft"]["point"]["study"]["offset"]
    delta=[arb(23)/25*arb(2)**-20/(h*h+offset) for h in heights]
    denominators=[prod(x-y for j,y in enumerate(delta) if i!=j) for i,x in enumerate(delta)]
    beta=[arb(1) if i==1 else denominators[1]/d for i,d in enumerate(denominators)]
    assert all(sum(b*x**k for b,x in zip(beta,delta)).contains(0) for k in range(3))
    assert 19*(abs(beta[0])+abs(beta[3]))<arb(".01")
    return heights, beta


def verify():
    ctx.prec=320
    graph=order["graph"]
    heights,beta=four_height_weights()
    coeff=tuple(a-2*b for a,b in zip(order["COLOR_WEAK"],order["HYPERCHARGE"]))
    assert coeff==(3,-1,1,-1,-2)
    radius=arb(1)/50
    identity=acb_mat([[int(i==j) for j in range(19)] for i in range(19)])
    total=0
    for q,c in zip(order["CHARGES"],coeff):
        sign=1 if c>0 else -1
        weights=[sign*b for b in beta]
        spectra=[]
        for h in heights:
            roots=graph["laplacian"](q,h).eig(algorithm="rump")
            assert len(roots)==19 and all(z.imag.contains(0) for z in roots)
            levels=sorted(z.real for z in roots)
            assert all(a<b for a,b in zip(levels,levels[1:]))
            assert all(radius<a<23-radius for a in levels)
            spectra.append(levels)
        terms=[(level,w) for levels,w in zip(spectra,weights) for level in levels]
        total+=positive_half(terms,arb(11),radius)
        total+=positive_half([(-x,-w) for x,w in terms],arb(-11),radius)
        winner=1 if c>0 else 2
        m=(spectra[winner][0]+radius).upper()
        assert weights[winner]>=1 and m+arb(1)/2<arb(13)/5
        assert all(x-radius>m for i in (0,3) for x in spectra[i])
        assert all(x-radius>m+arb(1)/2 for i in (1,2) for j,x in enumerate(spectra[i])
                   if (i,j)!=(winner,0))
        # 独立在一个有理谱参数用原矩阵直接求逆，检验强余量的符号与尺度。
        traces=[(graph["laplacian"](q,h)+identity).inv().trace().real for h in heights]
        assert sum(b*t for b,t in zip(weights,traces))>6/(49*(1+arb(13)/5)**4)
    assert total==380 and arb(".99")/48>arb(1)/49
    print("四个高度、五类外尔荷的分段证书",total,"段；五个单位谱标尺的原矩阵逆迹均通过")



if __name__=="__main__":
    verify()
