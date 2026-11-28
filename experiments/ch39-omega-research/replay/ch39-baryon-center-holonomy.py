"""三个四步环的中心荷、Haar 收缩和完整联合和乐的观测门槛。"""
from fractions import Fraction
from itertools import combinations, pairwise, permutations
from pathlib import Path
from runpy import run_path

geometry = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))


def sign(order):
    inversions = sum(i > j for i,j in combinations(order,2))
    return (-1)**inversions


def verify():
    edges = set(geometry["edges"])
    loops = ((14,0,7,5,14), (14,3,8,2,14), (14,4,6,1,14))
    support = {tuple(sorted(e)) for loop in loops for e in pairwise(loop)}
    assert len(support) == 12 and support <= edges
    triangles = [set(combinations(triple,2)) for triple in combinations(range(19),3)
                 if set(combinations(triple,2)) <= edges]
    assert len(triangles) == 529 and max(len(triangle & support) for triangle in triangles) == 2
    six_faces = []
    for p,a,b,c,_ in loops:
        for face in ((p,a,b), (p,b,c)):
            triangle = set(combinations(sorted(face),2))
            assert triangle in triangles and len(triangle & support) == 2
            six_faces.append(triangle)
        u,v,clock = geometry["walk_product"]((p,a,b,c,p))
        assert (u,v) == (299,20) and not any(clock.values())
    assert set.union(*six_faces) >= support

    # Monomial keys give one (row,column) pair for each independent matrix A,B,C.
    weights = {tuple(zip(rows,cols,strict=True)): sign(rows)*sign(cols)
               for rows in permutations(range(3)) for cols in permutations(range(3))}
    assert len(weights) == 36
    second_moment = Fraction(sum(k*k for k in weights.values()),3**3)
    assert second_moment == Fraction(4,3)
    assert second_moment/12 == Fraction(1,9)
    identity = sum(k for key,k in weights.items() if all(i == j for i,j in key))
    assert identity == 6
    print("边数、三角面数、每面最多覆盖的支持边数",len(support),len(triangles),2)
    print("混合行列式的 Haar 平方均值、扰动斜率",second_moment,second_moment/12)


if __name__ == "__main__":
    verify()
