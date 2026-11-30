"""双钟同时复共轭下的不变源强：十一处定标的最低绕行次数与全环放大。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb

study = run_path(str(Path(__file__).with_name("ch39-odd-loop-monotone-source.py")))


def verify():
    model = study["lift"]["decade"]["equal"]["shell"]()[0]
    cycle = (0,7,3,8)
    edges = {(i,j):(d,u) for i,j,d,u in model["edges"]}
    exponents = {724:0,804:0}
    for i,j in zip(cycle,cycle[1:]+cycle[:1]):
        d,_ = edges[min(i,j),max(i,j)]
        if d in exponents:
            exponents[d] += 1 if i<j else -1
    assert exponents == {724:2,804:-1}
    x = []
    for h in study["heights"]:
        ph = model["phases"](acb.zeta_zero(h).imag)
        x.append((ph[724]**2*ph[804].conjugate()).real)
    order = sorted(x,key=lambda a:a.mid())
    assert all(a < b for a,b in zip(order,order[1:]))
    rates = [arb(study["returns"]["expected_ratios"][h][1],arb(".000001"))**2
             for h in study["heights"][8:]]
    def base(t):
        return prod(t-v for v in x[:8])
    nodes = x[8:]
    y = [(1/r-1)/base(t) for r,t in zip(rates,nodes)]
    d01 = (y[1]-y[0])/(nodes[1]-nodes[0])
    d12 = (y[2]-y[1])/(nodes[2]-nodes[1])
    d012 = (d12-d01)/(nodes[2]-nodes[0])
    def parts(t):
        h = base(t)
        p = 1+h*(y[0]+(t-nodes[0])*(d01+d012*(t-nodes[1])))
        return p, h*prod(t-v for v in nodes)

    p,d = parts(arb(".9512"))
    assert p < 0 and d < 0
    bound = -p/d
    p,d = parts(arb(".4371"))
    assert d < 0 and p+bound*d > 300
    for i in range(32768):
        t = (arb(-1)+arb(i)/16384).union(arb(-1)+arb(i+1)/16384)
        p,d = parts(t)
        assert 0 < p-125*d < 330
    print("双钟反射不变的非负强度最低为十一次，全圆最大倍率的下确界在300到330之间")


if __name__ == "__main__":
    verify()
