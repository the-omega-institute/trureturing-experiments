"""四步荷一闭路的解析源强修正，保留八处原标定并匹配三处实际近返回。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

study = run_path(str(Path(__file__).with_name("ch39-odd-loop-monotone-source.py")))


def verify():
    lift = study["lift"]
    model = lift["decade"]["equal"]["shell"]()[0]
    edges = {(i,j):(d,u) for i,j,d,u in model["edges"]}
    x = [lift["triangle"](edges,model["phases"](acb.zeta_zero(h).imag),(0,7,3,8))
         for h in study["heights"]]
    ordered = sorted(x[:8],key=lambda v:v.mid())
    assert all(a < b for a,b in zip(ordered,ordered[1:]))
    rates = [arb(study["returns"]["expected_ratios"][h][1],arb(".000001"))**2
             for h in study["heights"][8:]]
    def zeros(t):
        return prod(t-v for v in x[:8])
    nodes = x[8:]
    values = [(1/r-1)/zeros(t) for r,t in zip(rates,nodes)]
    # 以最后三个节点作牛顿插值，保留相近读数的差分关系。
    slopes = [(values[i+1]-values[i])/(nodes[i+1]-nodes[i]) for i in (0,1)]
    quadratic = (slopes[1]-slopes[0])/(nodes[2]-nodes[0])
    assert quadratic < 0
    for i in range(2048):
        t = (arb(-1)+arb(i)/1024).union(arb(-1)+arb(i+1)/1024)
        q = values[0]+(t-nodes[0])*(slopes[0]+quadratic*(t-nodes[1]))
        assert 1+zeros(t)*q > arb(".65")

    # 直接路径与闭路两通道的常复振幅在相对相位为实系数时给 A+B Re W。
    all_rates = [arb(1)]*8+rates
    indices = (7,8,9)
    signs = (1,1,-1)
    system = arb_mat([[all_rates[i],all_rates[i]*x[i],s] for i,s in zip(indices,signs)])
    a,b,e = system.solve(arb_mat([[1]]*3)).entries()
    assert a > abs(b) and arb(".03580") < e < arb(".03584")
    assert all(abs(r*(a+b*t)-1) < e for j,(r,t) in enumerate(zip(all_rates,x)) if j not in indices)
    y = system.transpose().solve(arb_mat([[0],[0],[1]])).entries()
    assert all(s*v > 0 for s,v in zip(signs,y))
    print("保持八处时没有非恒定解析单调解。允许非单调时，全窗严格正的最低次数为十；仿射源的最优误差",e.str(5))


if __name__ == "__main__":
    verify()
