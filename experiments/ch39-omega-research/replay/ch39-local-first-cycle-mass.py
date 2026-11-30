"""原壳与保边细分的每个物质站怎样从局域返回读到首次成环的系数。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]


def check_grid(scale, far):
    finite = six["spectrum"].__globals__["finite"]
    model = finite["pencil"].__globals__["model"]
    nodes = 19
    edges = []
    for i,j,chord,link in model["edges"]:
        count = len(finite["steps"](scale, chord, chord in far)) if scale else 1
        path = [i,*range(nodes,nodes+count-1),j]
        nodes += count-1
        for a,b in zip(path,path[1:]):
            edges.append((a,b,chord,link if a == i else acb(1)))
    anchor, flat = acb_mat(nodes,nodes), acb_mat(nodes,nodes)
    neighbors = [[] for _ in range(nodes)]
    for a,b,chord,link in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
        if chord <= 56:
            anchor[a,b], anchor[b,a] = link, link.conjugate()
            flat[a,b] = flat[b,a] = 1
    tri, count = anchor**3, flat**3
    value = [tri[i,i].real for i in range(nodes)]
    weight = [int(count[i,i].real.unique_fmpz()) for i in range(nodes)]
    h = arb(1207)/arb(1207**2+75).sqrt()
    distance = {}
    for level in range(3):
        for i in range(nodes):
            if weight[i]:
                ratio = value[i]/weight[i]
                assert (ratio-h).contains(0) and abs(ratio-h) < arb("1e-40")
                distance.setdefault(i, level)
        if len(distance) == nodes:
            break
        # 自身或走到相邻站，再沿同边返回。任意钟相位在往返中消去。
        value = [val+sum(value[j] for j in adjacent) for val,adjacent in zip(value,neighbors)]
        weight = [val+sum(weight[j] for j in adjacent) for val,adjacent in zip(weight,neighbors)]
    assert len(distance) == nodes
    return Counter(distance.values())


def verify():
    native["refresh_geometry"]()
    assert check_grid(0, ()) == {0:12,1:7}
    for size, classes in ((37257,(632,804)), (78597,(632,724,804))):
        grids = six["grids"](size, classes)
        expected = {0:12,1:25,2:6} if size == 37257 else {0:12,1:25}
        assert all(check_grid(scale, far) == expected for scale,far in grids)
        print("网格数、按最短往返的三/五/七步站点数", len(grids),
              [expected.get(i,0) for i in range(3)])


if __name__ == "__main__":
    verify()
