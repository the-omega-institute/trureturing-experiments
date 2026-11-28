"""以同一手征重谱的预解式检查全格最优色制备的电磁读数。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_poly, ctx

em = run_path(str(Path(__file__).with_name("ch39-optimal-chiral-polarization.py")))
graph, three = em["graph"], em["three"]


def data(shift):
    a = (-1,-1,2)
    hyper, weak = em["current"]["current_weights"]((a,))
    coeff = {q:hyper[q]+weak[q] for q in hyper.keys()|weak.keys() if hyper[q]+weak[q]}
    assert sum(coeff.values()) == 0
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    pole = graph["soft"]["pole"]
    interior = sorted(set(range(19))-set(graph["boundary_sites"]()))
    gap = (arb(3267)/3268).sqrt()/817
    weights = [arb(gap if i == pole else 18-degree[i]) for i in interior]
    heights,_,_,_,beta = three["three_height_weights"](graph,tuple(n+shift for n in three["NUMBERS"]))
    num,den = arb_poly([]),arb_poly([1])
    for h,b in zip(heights,beta,strict=True):
        fn,fd = arb_poly([]),arb_poly([1])
        for q,n in coeff.items():
            lap = graph["laplacian"](q,h)
            d = acb_mat([[w.sqrt()*lap[i,j] for j in range(19)] for i,w in zip(interior,weights,strict=True)])
            c = (-d*d.conjugate().transpose()).charpoly().coeffs()
            assert all(x.imag.contains(0) and x.real > 0 for x in c)
            p = arb_poly([x.real for x in c])
            fn,fd = fn*p + n*p.derivative()*fd, fd*p
        assert all(fn[j].contains(0) for j in (fd.degree()-1,fd.degree()-2))
        fn = arb_poly(fn.coeffs()[:fd.degree()-2])
        num,den = num*fd+b*fn*den, den*fd
    # 荷无关的逐行绝对值界来自无权图，包含软边权 <= 1。
    neighbor = {i:set() for i in degree}
    for i,j,_,_ in graph["geo"]["edges"]:
        neighbor[i].add(j)
        neighbor[j].add(i)
    ceiling = sum(w*v*((degree[i]+degree[j])*int(j in neighbor[i])+len(neighbor[i]&neighbor[j]))**2
                  for i,w in zip(interior,weights,strict=True)
                  for j,v in zip(interior,weights,strict=True) if i!=j)
    epsilon = arb(4)/262143 * arb(10)/3 * sum(abs(b) for b in beta)
    return num*(arb(1)/36), den, epsilon, ceiling, gap


def positive_on_initial_interval(poly, cutoff):
    # x=cutoff*u/(1+u)，按 Horner 次序构造 (1+u)^deg P(x)。
    u = arb_poly([0,1])
    result, power = arb_poly([]), arb_poly([1])
    for coefficient in reversed(poly.coeffs()):
        result = result*cutoff*u + coefficient*power
        power *= 1+u
    return all(c > 0 for c in result.coeffs())


def verify():
    ctx.prec = 384
    x, cutoff = arb_poly([0,1]), 512
    for shift in (-1,0,1,2,3):
        n,d,e,c,g = data(shift)
        sign = 1 if shift == 3 else -1
        n *= sign
        assert n.degree() == 333 and d.degree() == 336
        assert all(v>0 for v in n.coeffs()) and all(v>0 for v in d.coeffs())
        # 此两多项式为 |R_a| 与高型误差上界 16 倍之差清正分母所得。
        small = n*(x+9*g)*(x+18) - 16*e*d*((x+18)+15*(x+9*g))
        large = n*(x+9*g)**3 - 16*e*c*d
        assert positive_on_initial_interval(small,cutoff)
        assert all(v>0 for v in large(x+cutoff).coeffs())
        print("三编号位移、全正轴符号、相对偏差上界", shift,sign,"1/16")


if __name__ == "__main__":
    verify()
