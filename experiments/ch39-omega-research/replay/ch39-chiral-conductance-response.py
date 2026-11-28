"""逐边改变原电导，在同一高度比较边关联作用和三步手征作用。"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def identity(size):
    return acb_mat([[int(i==j) for j in range(size)] for i in range(size)])


def determinant(matrix):
    value = matrix.det()
    assert value.imag.contains(0) and value.real > 0
    return value.real


def verify():
    ctx.prec = 256
    edges = [(i,j) for i,j,_,_ in shell["geo"]["edges"]]
    assert len({tuple(sorted(e)) for e in edges}) == len(edges) == 135
    degree = Counter(i for pair in edges for i in pair)
    boundary = set(shell["boundary_sites"]())
    assert boundary == {6,7,8}
    interior = sorted(set(range(19))-boundary)
    pole = shell["soft"]["pole"]
    gap = (arb(3267)/3268).sqrt()/817
    weights = [arb(gap if i==pole else 18-degree[i]).sqrt() for i in interior]
    site_unit, inside_unit = identity(19), identity(16)
    mean_bound = Fraction(2*len(edges),19)
    edge_upper = ((1+2*mean_bound)/(1+mean_bound))**19
    chiral_lower = Fraction(73,19)**15
    assert chiral_lower/edge_upper > 2112

    for number in (1,14,2346292):
        lap = shell["laplacian"](1,acb.zeta_zero(number).imag)
        block = acb_mat([[w*lap[i,j] for j in range(19)] for i,w in zip(interior,weights,strict=True)])
        edge_base = determinant(site_unit+lap)
        squared = block*block.conjugate().transpose()
        boundary_base = determinant(inside_unit+squared)
        all_edge_ratio = determinant(site_unit+2*lap)/edge_base
        all_boundary_ratio = determinant(inside_unit+4*squared)/boundary_base
        assert all_boundary_ratio>2112*all_edge_ratio
        print("全部电导同倍增强时两个配分函数响应之比",number,(all_boundary_ratio/all_edge_ratio).str(13))
        invisible, second_differences = set(), []
        edge_reading = None
        for i,j in edges:
            phase = -lap[i,j]/abs(lap[i,j])
            b = acb_mat(19,1)
            b[i,0], b[j,0] = 1, -phase.conjugate()
            row = b.conjugate().transpose()
            increment = b*row
            restricted = acb_mat([[w*b[k,0]] for k,w in zip(interior,weights,strict=True)])*row
            readings = []
            for x in (1,2):
                changed = block+x*restricted
                readings.append(determinant(inside_unit+changed*changed.conjugate().transpose())/boundary_base)
            curvature = readings[1]-2*readings[0]+1
            if i in boundary and j in boundary:
                assert all(restricted[k,jj].is_zero() for k in range(16) for jj in range(19))
                assert all(abs(value-1)<arb("1e-30") for value in readings)
                invisible.add((i,j))
            else:
                assert curvature > arb(".00364")
                second_differences.append(curvature)
            if (i,j)==(6,7):
                edge_reading = determinant(site_unit+lap+increment)/edge_base
                assert edge_reading > arb(11)/10
        assert invisible=={(6,7),(6,8),(7,8)} and len(second_differences)==132
        print("零点、边(6,7)电导加一的边关联配分函数比、可见单边最小二阶差分",
              number,edge_reading.str(13),min(second_differences).str(13))


if __name__ == "__main__":
    verify()
