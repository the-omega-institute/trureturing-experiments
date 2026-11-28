"""用原壳的三个步长闭路区分四个满度站，核验不随高度缩小的质量隙。"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def verify():
    ctx.prec = 320
    geo = graph["geo"]
    degree = Counter(i for u,v,_,_ in geo["edges"] for i in (u,v))
    full = sorted(i for i in degree if degree[i] == 18)
    edges = {(i,j):d for i,j,d,_ in geo["edges"]}
    assert len(full) == 4 and {edges[i,j] for i,j in combinations(full,2)} == {68,200}
    pole = graph["soft"]["pole"]
    boundary = set(full)-{pole}
    p = geo["sites"][pole]
    x,y = [geo["sites"][i] for i in sorted(boundary)[:2]]
    radius = geo["dot"](p,p)
    a = radius*(radius+geo["dot"](p,x)+geo["dot"](x,y)+geo["dot"](y,p))
    b = radius*geo["det"](p,x,y)**2
    assert Fraction(a*a, a*a+b) == Fraction(3267,3268)
    # 该原面含极点，三边都没有钟。若其单位相位为单位根，
    # z²+z⁻² 既是代数整数又是有理数，故必须为整数。
    double_trace = 4*Fraction(a*a,a*a+b)-2
    assert double_trace == Fraction(1633,817) and double_trace.denominator>1
    assert degree[pole]==18 and all(i==pole or (min(i,pole),max(i,pole)) in edges for i in range(19))
    print("无钟面 z²+z⁻² 的精确有理值",double_trace)
    cosine = (arb(3267)/3268).sqrt()
    gap = cosine/817
    print("四面实 Wilson 读数的间距、平方质量统一下界",gap.str(14),(9*gap).str(14))
    for number in (1,14,2346292):
        height = acb.zeta_zero(number).imag
        lap = graph["laplacian"](1,height)
        faces = {}
        for i,j,k in combinations(full,3):
            for u,v in ((i,j),(j,k),(k,i)):
                assert abs(abs(lap[u,v])-1) < arb("1e-45")
            faces[i,j,k] = (-lap[i,j]*lap[j,k]*lap[k,i]).real
        selected = max(faces, key=lambda face: faces[face].mid())
        assert set(selected) == boundary == set(graph["boundary_sites"]())
        for face,value in faces.items():
            predicted = -cosine + (gap if face == selected else 0)
            assert abs(value-predicted) < arb("1e-45")
        interior = sorted(set(range(19))-boundary)
        weights = {i: gap if i == pole else 18-degree[i] for i in interior}
        d = acb_mat([[arb(weights[i]).sqrt()*lap[i,j] for j in range(19)] for i in interior])
        values = (d*d.conjugate().transpose()).eig(multiple=True)
        assert all(z.imag.contains(0) for z in values)
        eigen = sorted(z.real for z in values)
        assert 9*gap < eigen[0] < 342*gap < 18 < eigen[1]
        print("荷一零点、选中站、首个正平方质量", number,selected,eigen[0].str(12))


if __name__ == "__main__":
    verify()
