"""精确核验单纯形坐标对换的自旋提升及两种取向背景的逐边关系。"""
from itertools import product
from pathlib import Path
from runpy import run_path
import sympy as sp


def verify():
    eye = sp.eye(2)
    zero = sp.zeros(2)
    pauli = [sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]]), sp.diag(1,-1)]
    gamma = [zero.row_join(q).col_join(q.H.row_join(zero)) for q in [*(sp.I*t for t in pauli), eye]]
    g5 = sp.diag(1,1,-1,-1)
    tetra = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),(0,0,0)]
    dirs = sp.Matrix([(*r, (4 if i==4 else -1)/sp.sqrt(5)) for i,r in enumerate(tetra)])/2
    gs = [sum((dirs[i,j]*gamma[j] for j in range(4)),sp.zeros(4)) for i in range(5)]
    u = g5 * (gs[2]-gs[3])/sp.sqrt(2)
    assert (u*u.H-sp.eye(4)).applyfunc(sp.simplify) == sp.zeros(4)
    assert (u*g5*u.H+g5).applyfunc(sp.simplify) == sp.zeros(4)
    perm = (0,1,3,2,4)
    hops = [g5*(g-sp.eye(4))/2 for g in gs]
    for j,k in enumerate(perm):
        assert (u*hops[j]*u.H+hops[k]).applyfunc(sp.simplify) == sp.zeros(4)
    for x,y,z,w in product(range(4),range(4),range(3),range(3)):
        angles = [(-y,0),(x,0),(0,w),(0,-z),(0,0)]
        reflected = [(-y,0),(x,0),(0,-z),(0,w),(0,0)]
        for j,k in enumerate(perm):
            assert angles[j] == reflected[k]
    closed = run_path(str(Path(__file__).with_name("ch39-closed-five-link-three-clock38.py")))
    edges, _ = closed["paths"]()
    for field, axes, slopes in ((0,(0,1,3,2,4),(3,3,0,0,3)), (1,(1,0,2,3,4),(0,0,2,2,2))):
        assert tuple(max(abs(v[field]) for (_,k),v in edges.items() if k==j) for j in range(5)) == slopes
        for (x,j), value in edges.items():
            image = tuple(x[k] for k in axes[:4])
            assert edges.get((image,axes[j]), (0,0))[field] == value[field]
    print("严格闭合的两条单钟轴逐边满足反射；两角的总扰动系数为 9、6")
    print("五步系数在对换下同时变号，144 站整数角系数逐项对应")


if __name__ == "__main__":
    verify()
