"""两份色制备沿同一三步手征质量块改变共同裸平方质量的严格比较。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def counts(rows):
    coeff = Counter()
    for row, multiplicity in rows:
        for k in row:
            for q, sign in ((1,1),(1,1),(-4,-1),(2,-1)):
                coeff[abs(q+sign*k)] += multiplicity
    return {q:n for q,n in coeff.items() if n}


def polynomials(charges):
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    pole = graph["soft"]["pole"]
    interior = sorted(set(range(19))-set(graph["boundary_sites"]()))
    gap = (arb(3267)/3268).sqrt()/817
    weights = [gap if i == pole else arb(18-degree[i]) for i in interior]
    data = []
    for zero in acb.zeta_zeros(1,14):
        row = {}
        for q in charges:
            lap = graph["laplacian"](q,zero.imag)
            d = acb_mat([[w.sqrt()*lap[i,j] for j in range(19)] for i,w in zip(interior,weights,strict=True)])
            poly = (-d*d.conjugate().transpose()).charpoly().coeffs()
            assert all(c.imag.contains(0) and c.real > 0 for c in poly)
            row[q] = arb_poly([c.real for c in poly])
        data.append(row)
    return data


def verify():
    ctx.prec = 384
    # 两份制备同乘分母 637；正号为 (1,12)/13，负号为 (46,3)/49。
    coeff = counts([((-1,-1,2),49),((-4,0,4),588),((-2,-2,4),-598),((-9,4,5),-39)])
    assert sum(coeff.values()) == 0
    data = polynomials(coeff)
    numerator, denominator = arb_poly([]), arb_poly([1])
    for row in data:
        part, common = arb_poly([]), arb_poly([1])
        for q, n in coeff.items():
            p = row[q]
            part, common = part*p + common*n*p.derivative(), common*p
        # 每个高度的质量清单等长，总迹由各行的能量决定，与荷无关。
        degree = common.degree()
        assert all(part[i].contains(0) for i in (degree-1, degree-2))
        part = arb_poly(part.coeffs()[:degree-2])
        numerator, denominator = numerator*common + denominator*part, denominator*common
    assert denominator.degree() == 2240 and numerator.degree() == 2237
    assert all(c < 0 for c in numerator.coeffs())
    assert all(c > 0 for c in denominator.coeffs())
    normalization = 14*637
    leading = -numerator[2237]/(2*normalization)
    assert leading > 0
    for mass in (0,1):
        value = sum(n*row[q](arb(mass)).log() for row in data for q,n in coeff.items())/normalization
        assert value > 0
        print("平方质量与同一手征行列式的得分差",mass,value.str(14))
    print("导数分子的负系数数目、大平方质量的二次衰减系数",len(numerator.coeffs()),leading.str(14))


if __name__ == "__main__":
    verify()
