"""十三与十四枚等权真实零点上的原物质高斯行列式，覆盖全部正平方质量。"""
from functools import reduce
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_poly, ctx

root = Path(__file__).resolve().parent
sharp = run_path(str(root/"ch39-weyl-sharp-physical-ranges.py"))
graph = sharp["adjacent"]["source"]["graph"]


def color_counts(row):
    return [sum(abs(q+s*k)==j for q,s in ((1,1),(1,1),(-4,-1),(2,-1)) for k in row)
            for j in range(12)]


def comparison(determinants, counts, sample_count):
    common = reduce(gcd, counts)
    powers = [n//common for n in counts]
    assert sum(powers) == 0
    products = []
    for sign in (-1, 1):
        poly = arb_poly([1])
        for d,n in zip(determinants,powers):
            if sign*n > 0:
                poly *= d**abs(n)
        products.append(poly)
    degree = sum(max(0,n) for n in powers)*19*sample_count
    difference = products[0]-products[1]
    # 每个荷使用同一带权图。Tr L 与 Tr L² 都与边相位无关，
    # 因而两个首一乘积的最高三项精确抵消。
    assert all(difference[j].contains(0) for j in (degree,degree-1,degree-2))
    return arb_poly([difference[j] for j in range(degree-2)])


def verify():
    ctx.prec = 320
    rows, vertices = sharp["admissible_vertices"]()
    oriented = rows+[tuple(-k for k in row) for row in rows]
    counts = [color_counts(row) for row in oriented]
    assert all(vertices[3][i]+vertices[0][i] == vertices[1][i]+vertices[2][i] for i in range(8))
    assert [int(28600*p) for p in vertices[3]] == [2902,0,1060,17553,4463,2610,0,12]
    determinants = [arb_poly([1]) for _ in range(12)]
    for n, zero in enumerate(acb.zeta_zeros(1,14), 1):
        for q in range(12):
            coefficients = (-graph["laplacian"](q, zero.imag)).charpoly().coeffs()
            assert all(c.imag.contains(0) for c in coefficients)
            real = [c.real for c in coefficients]
            if q == 0:
                assert real[0].contains(0)
                real[0] = arb(0)  # 中性图拉普拉斯的常向量是精确零模。
            determinants[q] *= arb_poly(real)
        if n < 13:
            continue
        directions = []
        for i in range(8):
            delta = [a-b for a,b in zip(counts[i],counts[i+8])]
            gap = comparison(determinants, delta, n)
            coeff = [c for c in gap.coeffs() if not c.is_zero()]
            if (n,i) == (13,5):
                signs = [1 if c>0 else -1 if c<0 else 0 for c in coeff]
                assert 0 not in signs and signs[0] == 1 and signs[-1] == -1
                assert sum(a!=b for a,b in zip(signs,signs[1:])) == 1
                low, high = arb("18.567102263324"), arb("18.567102263326")
                assert gap(low)>0>gap(high)
                print("十三枚零点的唯一正平方质量临界区间", low.union(high).str(17))
                directions.append((0,8))
            else:
                sign = -1 if i == 3 else 1
                assert all(sign*c>0 for c in coeff) and coeff
                directions.append((0,) if sign>0 else (8,))
        # 顶点形成平行四边形；在两种可能朝向中，逐一与两邻点比较。
        for choice in product(*directions):
            for statistics in (1,-1):
                chosen = choice if statistics == 1 else tuple(8-d for d in choice)
                for other in (1,2):
                    delta = [sum(int(28600*(p-w))*counts[i+d][q]
                                 for i,(p,w,d) in enumerate(zip(vertices[3],vertices[other],chosen)))
                             for q in range(12)]
                    gap = comparison(determinants, delta, n)
                    coeff = [c for c in gap.coeffs() if not c.is_zero()]
                    assert coeff and all(statistics*c>0 for c in coeff)
        print("等权零点数与全正质量上最优的无向顶点", n, 3)


if __name__ == "__main__":
    verify()
