"""在十二阶色迹达到锐界时，求所有色谱型组合和共轭混合的物理读数范围。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_mat

root = Path(__file__).resolve().parent
ledger = run_path(str(root/"ch39-weyl-color-moments.py"))
adjacent = run_path(str(root/"ch39-native-currents-adjacent.py"))


def admissible_vertices():
    support = (1, 2, 3, 4, 6, 7)
    rows = [(b, -j, j-b) for b in support for j in range(1, b//2+1)
            if j in support and b-j in support]
    occ = [fmpq(sum(n*sum(abs(i) == k for i in row)
                    for row, n in zip(ledger["PROFILES"], ledger["COUNTS"])), sum(ledger["COUNTS"]))
           for k in support]
    matrix = fmpq_mat([[sum(abs(x) == k for x in row) for row in rows] for k in support])
    assert matrix.rank() == 6 and len(rows) == 8
    vertices = set()
    for basis in combinations(range(8), 6):
        active = fmpq_mat([[matrix[j, i] for i in basis] for j in range(6)])
        if active.det() == 0:
            continue
        w = active.solve(fmpq_mat([[x] for x in occ])).entries()
        if min(w) < 0:
            continue
        vertex = [fmpq(0)]*8
        for i, weight in zip(basis, w):
            vertex[i] = weight
        assert sum(vertex) == 1
        vertices.add(tuple(vertex))
    assert len(vertices) == 4
    return rows, sorted(vertices)


def verify():
    ctx.prec = 320
    rows, vertices = admissible_vertices()
    orientations = [(row,) for row in rows]+[(tuple(-k for k in row),) for row in rows]
    for shift in (-1, 0, 1):
        numbers = tuple(n+shift for n in adjacent["three"]["NUMBERS"])
        result = adjacent["forward"](numbers, orientations)
        readings = [(*g, y[0]+t[0], y[1]+t[1]) for g, y, t in result]
        # 对每个凸包顶点，其每种谱型可独立选择共轭。所有线性极值都在此列。
        corners = []
        for v in vertices:
            active = [(i, p) for i, p in enumerate(v) if p]
            for choices in product((0, 8), repeat=len(active)):
                corners.append([sum(arb(p)*readings[i+c][col] for (i,p), c in zip(active, choices))
                                for col in range(4)])
        for column in range(4):
            data = [entry[column] for entry in corners]
            least = min(x.lower() for x in data).union(min(x.upper() for x in data))
            highest = max(x.lower() for x in data).union(max(x.upper() for x in data))
            assert (least.rad()+highest.rad()) < arb("1e-12")
            if shift < 0:
                assert least < 0 < highest
            elif column in (0, 3):
                assert highest < 0
            else:
                assert least > 0
            print("位移、读数及最小值与最大值", shift, column, least.str(11), highest.str(11))

        # 若整体反号等概率，则总和只看单个色权的绝对值直方图。
        # 每个顶点必须给同一个读数。区间相交与解析的线性推导互相校验。
        sym = [[sum(arb(p)*(readings[i][col]+readings[i+8][col])/2
                    for i, p in enumerate(vertex)) for col in range(4)] for vertex in vertices]
        for col in range(4):
            assert all(sym[0][col].overlaps(row[col]) for row in sym)
        print("共轭对称的四项物理读数", shift, [x.str(12) for x in sym[0]])


if __name__ == "__main__":
    verify()
