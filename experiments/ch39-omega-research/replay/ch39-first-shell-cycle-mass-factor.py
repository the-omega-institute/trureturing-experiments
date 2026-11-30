"""首次成环的原壳输运直接给出有限质量分裂所需的规范不变实部。"""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

flow = run_path(str(Path(__file__).with_name("ch39-affine-scale-two-loop.py")))


def verify():
    native = flow["native"]
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    s = model["sites"]
    edges = {(i,j): (d,u) for i,j,d,u in model["edges"]}
    for d in (12,32):
        # ζ_d² 的虚二次域不等于静态闭路平方所在的 Q(√−3)。
        numerator = 867-d//2
        square_test = 3*(867**2-numerator**2)
        assert numerator and isqrt(square_test)**2 != square_test
    parent = list(range(len(s)))
    def root(i):
        while i != parent[i]:
            i = parent[i]
        return i
    cycles = 0
    for cutoff in (12,32,52,56):
        for (i,j), (d, _) in edges.items():
            if d == cutoff:
                a, b = root(i), root(j)
                if a == b:
                    cycles += 1
                else:
                    parent[a] = b
        assert cycles == (6 if cutoff == 56 else 0)
    assert sorted({d for d,_ in edges.values()})[:4] == [12,32,52,56]
    exponents = Counter()
    dot, det = model["dot"], model["det"]
    p = (17,17,17)
    first = []
    for i,j,k in combinations(range(19),3):
        if not all(pair in edges for pair in ((i,j),(j,k),(i,k))):
            continue
        ds = [edges[pair][0] for pair in ((i,j),(j,k),(i,k))]
        exponents[sum(ds)] += 1
        if max(ds) > 56:
            continue
        assert sorted(ds) == [12,52,56]
        a, b = 1, 0
        for v,t in ((s[i],s[j]),(s[j],s[k]),(s[k],s[i])):
            x = 51*(867+dot(p,v)+dot(v,t)+dot(t,p))
            y = -det(p,v,t)
            a,b = a*x-3*b*y, a*y+b*x
            unit = gcd(a,b)
            a,b = a//unit,b//unit
        assert a == 1207 and abs(b) == 5
        first.append((i,j,k))
    assert min(exponents) == 120 and exponents[120] == len(first) == 6
    adjacency = acb_mat(19,19)
    for (i,j),(d,link) in edges.items():
        if d <= 56:
            adjacency[i,j], adjacency[j,i] = link, link.conjugate()
    h = arb(1207)/arb(1207**2+75).sqrt()
    three_steps = adjacency**3
    h_computed = sum(three_steps[i,i] for i in range(19))/36
    assert h_computed.real.overlaps(h) and h_computed.imag.contains(0)
    for k in range(128):
        w = -arb(251)/1000+flow["hull"](k,k+1)/64000
        u = 1+5*w
        def squared(a,b):
            return a**2+2*b*(b-a)*(1-h)
        ratio = (squared(1-w,-2*u/25)/squared(1+4*w,18*u/25)).sqrt()
        assert 290 < ratio < 980
    print("弦平方达到 56 的循环秩、最小三步弦平方和及无向三角数", cycles, min(exponents), len(first))
    print("六三角共同 Wilson 实部、实际两圈分支的右下型质量倍率", h.str(16), "(290,980)")


if __name__ == "__main__":
    verify()
