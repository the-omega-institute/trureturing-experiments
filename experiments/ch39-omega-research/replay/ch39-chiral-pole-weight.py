"""改变三步几何读数在极点的系数，同时比较原两份制备。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

source = run_path(str(Path(__file__).with_name("ch39-chiral-bare-mass-witness.py")))
graph = source["graph"]


def mass_polynomials():
    coeff = source["counts"]([((-1,-1,2),49),((-4,0,4),588),((-2,-2,4),-598),((-9,4,5),-39)])
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    pole = graph["soft"]["pole"]
    interior = sorted(set(range(19))-set(graph["boundary_sites"]())-{pole}) + [pole]
    weights = [arb(18-degree[i]).sqrt() for i in interior[:-1]] + [arb(1)]
    data = []
    for zero in acb.zeta_zeros(1,14):
        row = {}
        for q in coeff:
            lap = graph["laplacian"](q,zero.imag)
            d = acb_mat([[w*lap[i,j] for j in range(19)] for i,w in zip(interior,weights,strict=True)])
            square = d*d.conjugate().transpose()
            minor = acb_mat([[square[i,j] for j in range(15)] for i in range(15)])
            full_s = (-square).charpoly().coeffs()
            minor_s = (-minor).charpoly().coeffs()
            assert all(c.imag.contains(0) and c.real>0 for c in full_s+minor_s)
            p = arb_poly([c.real for c in minor_s])
            constant = p*arb_poly([0,1])
            linear = arb_poly([c.real for c in full_s])-constant
            assert linear.degree() == 15 and all(c>0 for c in linear.coeffs())
            row[q] = p, linear
        data.append(row)
    return coeff,data


def baseline(coeff, data):
    numerator, denominator = arb_poly([]), arb_poly([1])
    for row in data:
        a, b = arb_poly([]), arb_poly([1])
        for q,c in coeff.items():
            p = row[q][0]
            a, b = a*p + c*b*p.derivative(), b*p
        degree = b.degree()
        assert all(a[j].contains(0) for j in (degree-1,degree-2))
        a = arb_poly(a.coeffs()[:degree-2])
        numerator, denominator = numerator*b + denominator*a, denominator*b
    assert all(v < 0 for v in numerator.coeffs())
    return len(numerator.coeffs())


def compact_polynomials(poly, degree, high, unit=128):
    coeffs = poly.coeffs()
    if high:
        return arb_poly([coeffs[i]*unit**i for i in range(degree,-1,-1)])
    return arb_poly([c*unit**i for i,c in enumerate(coeffs)])


def compact_data(data, high):
    result = []
    for row in data:
        ref, other = row[0]
        out = {}
        for q,(p,b) in row.items():
            cross = ref*b-other*p
            assert cross[30].contains(0)
            cross = arb_poly(cross.coeffs()[:30])
            # 高质量坐标再除去交叉差共同的 x；只改变正比例。
            delta = (arb_poly([cross[i]*128**i for i in range(29,-1,-1)]) if high
                     else compact_polynomials(cross,29,False))
            out[q] = (compact_polynomials(p,15,high), compact_polynomials(b,15,high), delta)
        result.append(out)
    return result


def cover(coeff, data, lo, hi, depth=0):
    box = lo.union(hi)
    terms = []
    for row in data:
        ab = {q:(p(lo).union(p(hi)), b(lo).union(b(hi))/256)
              for q,(p,b,_) in row.items()}
        a0,b0 = ab[0]
        for q,c in coeff.items():
            if q:
                terms.append((c*row[q][2](box),a0,b0,*ab[q]))

    def positive(left,right,steps):
        total = arb(0)
        for n,a0,b0,a,b in terms:
            r = ((1-left)*a + left*b).union((1-right)*a + right*b)
            r0 = ((1-left)*a0 + left*b0).union((1-right)*a0 + right*b0)
            if not r>0 or not r0>0:
                return False
            total += n/(r*r0)
        if total > 0:
            return True
        if steps == 0:
            return False
        middle = (left+right)/2
        return positive(left,middle,steps-1) and positive(middle,right,steps-1)

    if positive(arb(0),arb(1),3):
        return 1
    assert depth < 23, (lo.str(),hi.str())
    mid = (lo+hi)/2
    return cover(coeff,data,lo,mid,depth+1) + cover(coeff,data,mid,hi,depth+1)


def verify():
    ctx.prec = 320
    coeff, data = mass_polynomials()
    print("极点零权下质量导数分子的负系数数目",baseline(coeff,data),flush=True)
    for high in (False, True):
        count = cover(coeff,compact_data(data,high),arb(0),arb(1))
        print("质量坐标和极点系数全域的证明段数",high,count,flush=True)


if __name__ == "__main__":
    verify()
