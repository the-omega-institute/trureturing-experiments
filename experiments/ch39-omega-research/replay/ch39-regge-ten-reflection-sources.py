"""五个格向量的全部置换把角亏与闭线反射见证传到十种相邻层切片。"""
from itertools import combinations, permutations

import sympy as sp

steps = [sp.eye(4)[:,i] for i in range(4)] + [-sp.ones(4,1)]
metric = sp.eye(4)-sp.ones(4)/5


def shape(points):
    anchor = min(tuple(p) for p in points)
    return tuple(sorted(tuple(v-sp.Matrix(anchor)) for v in points))


def verify():
    simplices = []
    for order in permutations(range(4)):
        p = sp.zeros(4,1)
        vertices = [p]
        for i in order:
            p = p+steps[i]
            vertices.append(p)
        simplices.append(vertices)
    canonical = {shape(vertices) for vertices in simplices}
    assert len(canonical)==24
    # 顶点只取单位四方胞的十六种整数掩码，复用每个置换的精确像。
    vertex_set = {tuple(p) for vertices in simplices for p in vertices}
    h0=(steps[0]-steps[1]).T*metric
    refl0=sp.eye(4)-(steps[0]-steps[1])*h0
    directions = set()
    for perm in permutations(range(5)):
        m = sp.Matrix.hstack(*(steps[i] for i in perm[:4]))
        assert abs(m.det())==1 and m.T*metric*m==metric
        assert m*steps[4]==steps[perm[4]]
        images = {v:m*sp.Matrix(v) for v in vertex_set}
        assert {shape([images[tuple(v)] for v in vertices]) for vertices in simplices}==canonical
        i,j = perm[:2]
        h=(steps[i]-steps[j]).T*metric
        refl=sp.eye(4)-(steps[i]-steps[j])*h
        assert h*m==h0 and refl*m==m*refl0
        edge = steps[i]+steps[j]
        assert (h*edge)[0]==0 and (edge.T*metric*edge)[0]==sp.Rational(6,5)
        hinge = (steps[perm[2]],steps[perm[2]]+steps[perm[3]])
        assert all((h*v)[0]==0 and refl*v==v for v in hinge)
        directions.add(tuple(sorted((i,j))))
    assert directions==set(combinations(range(5),2))
    print("一百二十个整格等距映射保持全部二十四类四胞并传递十种切片的两个源")


if __name__=="__main__":
    verify()
