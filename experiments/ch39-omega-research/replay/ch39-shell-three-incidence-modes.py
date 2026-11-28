"""第五壳相对边站关联算子的三个手征零模、轮换分解与全双钟谱隙。"""
from collections import Counter, deque
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
geo = shell["geo"]
ALL = shell["edges"]
POLE = shell["POLE"]
SELECTED = {edge:d for edge,d in ALL.items() if d in (12,216,724,804)}
WALK = [0,7,5,6,1,8,0,7,5,6,3,8,0]


def rotation():
    sites = geo["sites"]
    return [sites.index((y,z,x)) for x,y,z in sites]


def distances(edges):
    distance = {0:0}
    waiting = deque([0])
    while waiting:
        i = waiting.popleft()
        for edge in edges:
            if i in edge:
                j = sum(edge)-i
                if j not in distance:
                    distance[j] = distance[i]+1
                    waiting.append(j)
    return distance


def verify_geometry():
    rotate = rotation()
    assert [i for i,j in enumerate(rotate) if i==j] == [POLE]
    for (i,j), d in ALL.items():
        pair = tuple(sorted((rotate[i],rotate[j])))
        assert pair != (i,j) and ALL[pair] == d
    assert len(ALL)==135 and Counter(SELECTED.values())=={12:3,216:6,724:6,804:6}
    assert all((rotate[i],rotate[j]) in SELECTED for i,j in SELECTED)
    assert all(shell["numerator"](i,j)==shell["numerator"](rotate[i],rotate[j]) for i,j in SELECTED)
    assert len(distances(SELECTED))==18 and max(distances(SELECTED).values())==4
    assert all(tuple(sorted(edge)) in SELECTED for edge in pairwise(WALK))
    for loop,clock724 in ((WALK[:7],-1),(WALK[6:],1)):
        a,b,counts = shell["walk_product"](loop)
        assert (a,b,counts[724],counts[804]) == (3952,765,clock724,-clock724)
    a,b,counts = shell["walk_product"](WALK)
    assert (a,b)==(13862629,6046560) and not any(counts.values())
    # |1-u²|²=4 sin²(arg u)。任一站至 0 不超过四步。
    holonomy = Fraction(12*765**2,3952**2+3*765**2)
    bound = holonomy/(18*20**2)
    assert bound>Fraction(56,1_000_000)
    print("全十九站与相对关联算子的指标、相对三扇区重数",135-19,21-18,[1,1,1])
    print("相对顶点磁拉普拉斯的统一谱隙下界",str(bound),float(bound))


def verify_heights():
    ctx.prec=256
    sites = [i for i in range(19) if i != POLE]
    raw = {(i,j):z for i,j,_,z in geo["edges"]}
    for n in (11366,11431,2346312,2346314):
        clock = geo["phases"](acb.zeta_zero(n).imag)
        incidence = acb_mat(21,18)
        for k,((i,j),d) in enumerate(SELECTED.items()):
            incidence[k,sites.index(i)] = -1
            incidence[k,sites.index(j)] = raw[i,j]*clock.get(d,1)
        positive = incidence.conjugate().transpose()*incidence
        def strictly_above(value):
            shifted = positive-acb_mat(18,18,[value if i==j else 0 for i in range(18) for j in range(18)])
            for k in range(1,19):
                minor = acb_mat([[shifted[i,j] for j in range(k)] for i in range(k)]).det()
                assert minor.imag.contains(0) and not minor.real.contains(0)
                if minor.real<0:
                    return False
            return True
        lo,hi = arb(0),arb(1)
        assert strictly_above(lo) and not strictly_above(hi)
        for _ in range(35):
            mid = (lo+hi)/2
            if strictly_above(mid):
                lo = mid
            else:
                hi = mid
        assert lo>arb("0.000056")
        print("实际编号、顶点最小本征值",n,lo.union(hi).str(12))


if __name__=="__main__":
    verify_geometry()
    verify_heights()
