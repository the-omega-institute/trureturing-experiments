"""以同一三步手征重谱计算全格最优制备的原三高度电磁读数。"""
from collections import Counter
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx

root = Path(__file__).resolve().parent
current = run_path(str(root/"ch39-native-electroweak-currents.py"))
source = current["source"]
graph, three = source["graph"], source["three"]
kernel = source["model"]["gauge"]["subtracted_kernel"]


def spectral_kernel(d):
    identity = acb_mat([[int(i == j) for j in range(16)] for i in range(16)])
    resolvent = (identity+d*d.conjugate().transpose()).inv()
    power = resolvent
    result = arb(0)
    for j in range(1, 19):
        beta = arb(factorial(j+1)**2)/factorial(2*j+3)
        trace = power.trace()
        assert trace.imag.contains(0)
        result += (-1)**(j+1)*beta*trace.real/j
        power = power*resolvent
    error = arb(16*factorial(20)**2)/(19*factorial(41))
    return result + arb(0,error.upper())


def verify():
    ctx.prec = 320
    a = (-1,-1,2)
    hyper, weak = current["current_weights"]((a,))
    coeffs = {q:(hyper[q]+weak[q]) for q in hyper.keys()|weak.keys()}
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    interior = sorted(set(range(19))-set(graph["boundary_sites"]()))
    pole = graph["soft"]["pole"]
    gap = (arb(3267)/3268).sqrt()/817
    roots = [arb(gap if i == pole else 18-degree[i]).sqrt() for i in interior]
    width = kernel(1+9*gap,arb(1))-kernel(1+342*gap,arb(1))+15*kernel(arb(19),arb(1))
    for shift in (-1,0,1,2,3):
        heights,_,_,_,beta = three["three_height_weights"](graph,tuple(n+shift for n in three["NUMBERS"]))
        total = arb(0)
        for h,b in zip(heights,beta,strict=True):
            for q,n in coeffs.items():
                if not n:
                    continue
                lap = graph["laplacian"](q,h)
                d = acb_mat([[w*lap[i,j] for j in range(19)] for i,w in zip(interior,roots,strict=True)])
                total += b*n*spectral_kernel(d)/36
        radius = (arb(4)/262143)*(arb(10)/3)*sum(abs(b) for b in beta)*width
        combined = total + arb(0,radius.upper())
        assert (combined > 0 if shift == 3 else combined < 0) and radius < arb(".00000348")
        print("组位移、低色型读数、任意全格最优制备的误差上界", shift,total.str(10),radius.str(10))


if __name__ == "__main__":
    verify()
