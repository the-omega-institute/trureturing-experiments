"""两侧取不同夸克超荷的站点跳变，审查任意固定复汤川核的奇异值。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, acb_mat, ctx

folder = Path(__file__).parent
jump = run_path(str(folder/"ch39-clock-jump-site-source.py"))
phase, adjoint = jump["phase"], jump["adjoint"]
prior = run_path(str(folder/"ch39-three-arm-ten-shapes.py"))
CERTIFICATES = (
    (-4, tuple(range(10)), (4717441,3219318,-262406,-5150180,-10000000,-944962,9441174,-116542,-4123677,1478827)),
    (2, (1,2,3,4,6,7,8,9), (6297680,-653782,-10000000,3709038,-2229504,5385596,-8659282,4633857)),
)


def responses(charge, z0, z1, source):
    new, old = z1**charge, z0**charge
    chord = abs(old-new)**2
    assert chord > 0
    transport = phase["edge_kernel"](new,charge)*phase["incidence_at"](old,charge)*source
    gram = adjoint(transport)*transport
    expected = acb_mat(3,3)
    for k, (_,_,_,c) in enumerate(phase["character_data"](charge)):
        assert abs(c)<1
        expected[k,k] = chord*(1-abs(c)**2)/(2*(1+(c*new).real))
    assert jump["zero"](gram-expected)
    values = [gram[k,k].real for k in range(3)]
    assert all(x>0 for x in values)
    geom = prod(values).root(3)
    return [v/geom for v in values]


def verify():
    ctx.prec = 256
    source = jump["inputs"]()
    geo = jump["geo"]
    points = []
    for n in range(2346312,2346457,16):
        phases = [geo["phases"](acb.zeta_zero(i).imag) for i in (n-1,n)]
        points.append(tuple(pair[724]*pair[804].conjugate() for pair in phases))
    for (charge, indexes, weights), window in zip(CERTIFICATES,prior["base"]["WINDOWS"]):
        rows = []
        for index in indexes:
            left, right = [responses(q,*points[index],source) for q in (1,charge)]
            rows.append([a*b for a in left for b in right])
        pos = sum(w for w in weights if w>0)
        neg = -sum(w for w in weights if w<0)
        factors = []
        for column in zip(*rows):
            plus = sum(w*x for w,x in zip(weights,column) if w>0)/pos
            minus = -sum(w*x for w,x in zip(weights,column) if w<0)/neg
            factors.append(plus/minus)
        bound = min(x.lower() for x in factors)
        lo,hi = [[arb(t)**2 for t in edge] for edge in window]
        assert lo[2]/sum(hi)>arb(1)/3 and max(hi[:2])/sum(lo)<arb(1)/3
        allowed = prior["shape"]([lo[0],lo[1],hi[2]])/prior["shape"]([hi[0],hi[1],lo[2]])
        assert bound > (arb("1.09232") if charge == -4 else arb("1.07572"))
        assert bound > allowed
        print("右侧荷、可证倍率下界、平方质量窗允许倍率", charge,bound.str(13),allowed.str(13))


if __name__ == "__main__":
    verify()
