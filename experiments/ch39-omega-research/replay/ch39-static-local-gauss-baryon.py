"""原壳上三个静止基本色荷满足逐站 Gauss 约束时的纯电能最低值。"""
from collections import Counter
from itertools import combinations_with_replacement,product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    ctx.prec = 160
    pole = shell["soft"]["pole"]
    tuned = set(shell["soft"]["star"]["orbit"])
    vertices = range(19)
    edges = shell["geo"]["edges"]
    assert len(edges) == len({(i,j) for i,j,_,_ in edges})
    assert all(i<j for i,j,_,_ in edges)
    assert all(any((i,j)==tuple(sorted((pole,v))) for i,j,_,_ in edges) for v in vertices if v!=pole)
    first = acb.zeta_zero(2346312).imag
    delta = (arb(23)/25)*arb(2)**-20/(first**2+shell["soft"]["point"]["study"]["offset"])
    assert first > 0 and 0 < delta < arb("1e-17")
    # 每条边以（总边数，软边数）计，先最小化总边数。
    dist = [[(0,0) if i == j else (100,0) for j in vertices] for i in vertices]
    hard = {(i,j) for i,j,_,_ in edges if pole not in (i,j) or not ({i,j}&tuned)}
    for i,j,_,_ in edges:
        dist[i][j] = dist[j][i] = (1,int((i,j) not in hard))
    for k,i,j in product(vertices,repeat=3):
        through = tuple(a+b for a,b in zip(dist[i][k],dist[k][j]))
        dist[i][j] = min(dist[i][j],through)
    def tree(terminals):
        return min(tuple(map(sum,zip(*(dist[v][i] for i in terminals)))) for v in vertices)
    counts = Counter(tree(t) for t in combinations_with_replacement(vertices,3))
    assert counts == {(0,0):19,(1,0):264,(1,1):6,(2,0):868,(2,1):18,(2,2):3,(3,0):152}
    boundary = shell["boundary_sites"]()
    assert sorted(boundary) == [6,7,8] and tree(boundary) == (2,0)
    assert sum(dist[pole][i][0] for i in boundary) == 3
    assert all(tuple(sorted((i,j))) in hard for i,j in zip(boundary,boundary[1:]+boundary[:1]))
    print("1330 个三静源位置多重集的（最少边数，所需软边数）计数",sorted(counts.items()))
    print("三条边界射线的基本静源有三个最低两边树，直达极点星树相对基态能量比 3/2。")


if __name__ == "__main__":
    verify()
