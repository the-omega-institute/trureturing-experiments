"""有限欧氏读数所需的带色费米暴露与一圈强耦合正性上限。"""
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb

base = run_path(str(Path(__file__).with_name("ch39-common-grid-thresholds.py")))
six = base["six"]


@cache
def coefficient(spin, n):
    moment = arb(1)
    for j in range(1,n+1):
        moment *= arb(j+spin)/(4*j+6)
    return (-1)**(n-1)*moment/(2*n)


def narrow_difference(nodes):
    n = len(nodes)-1
    order = 16
    homogeneous = [arb(1)] + [arb(0)]*order
    for x in nodes:
        for j in range(1,order+1):
            homogeneous[j] += x*homogeneous[j-1]
    denominator = coefficient(1,n)
    weights = [h*coefficient(0,n+j)/denominator for j,h in enumerate(homogeneous)]
    j = order+1
    tail = comb(n+j,n)*(nodes[-1]/4)**j / (1-(n+j+1)*nodes[-1]/(4*(j+1)))

    def evaluate(s):
        assert 0 < s < 1
        value = arb(0)
        for w in reversed(weights):
            value = w + s*value
        return s**n*value + arb(0,tail.upper())
    return evaluate


def scalar_kernel(s, x):
    # T=(1-u^2)/4，标量权为 3u^2 du。小参数用交错级数避免闭式相减。
    b = s*x/4
    if b < arb(1)/32:
        value = sum(coefficient(0,k)*(s*x)**k for k in range(1,25))
        return value+arb(0,(b**25/50).upper())
    a = 1+1/b
    root = a.sqrt()
    return a*root*(1/root).atanh()-a-arb(1)/3


def broad_difference(nodes):
    n = len(nodes)-1
    weights = [1/(coefficient(1,n)*product_difference(nodes,i)) for i in range(n+1)]
    return lambda s: sum(w*scalar_kernel(s,x) for w,x in zip(weights,nodes))


def product_difference(nodes, i):
    out = arb(1)
    for j,x in enumerate(nodes):
        if i!=j:
            out *= nodes[i]-x
    return out


def check_nodes(nodes, small, large, spectra, means, budget, narrow):
    n = len(nodes)-1
    evaluate = narrow_difference(nodes) if narrow else broad_difference(nodes)
    h = six["H"]
    ratios = []
    fixed = {g: sum(evaluate(1/v) for v in spectra[g,36])-sum(evaluate(1/v) for v in spectra[g,35])
             for g in large}
    for a,b in product(small,large):
        scale = means[b]/means[a]
        drift = sum(evaluate(1/(scale*v)) for v in spectra[a,36])
        drift -= sum(evaluate(1/(scale*v)) for v in spectra[a,35])
        ratios.append((abs(drift-fixed[b])/h**n).lower())
    least = min(ratios)
    cap = 2*n*budget
    # 下界换回三支逆耦合中的强支；x_0 是固定减法点，残差在此为零。
    norm = sum(1/abs(product_difference(nodes,j)) for j in range(1,n+1))
    raw = (least-cap)*h**n*abs(coefficient(1,n))/(norm*6*arb.pi())
    print("阶数、最大动量平方比、目标/H^n 的全网格下界与色预算上界、强支原读数残差",
          n, nodes[-1].str(6), least.str(12), cap.upper().str(12), raw.lower().str(9))
    return least, raw


def verify():
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    spectra = {(g,h):six["spectrum"](g[0],h,g[1]) for g,h in product(small+large,(35,36))}
    means = {g:(sum(v.log() for v in spectra[g,35][:9])/9).exp() for g in small+large}
    # 两个端点各须 alpha_3^{-1}(Qmatch)>0。原标量等非负暴露在上界中略去。
    budget = 6*(8*arb.pi()**2/arb("1.0583")**2+7*arb("26.87"))
    x0 = six["x"][0]
    nodes = [x0] + [j*arb("1e-7") for j in range(1,10)]
    target, raw = check_nodes(nodes,small,large,spectra,means,budget,True)
    assert target > 32072 and 18*budget < 28000 and raw > 0
    broad_nodes = [x0] + [arb(5)*j/2 for j in range(1,15)]
    target, raw = check_nodes(broad_nodes,small,large,spectra,means,budget,False)
    assert target > 2*28*budget and raw > arb("4e-17")


if __name__ == "__main__":
    verify()
