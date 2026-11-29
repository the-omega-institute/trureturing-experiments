"""三色各一粒子时，八种色荷取完整协变格林函数并保留交换自项。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

source = Path(__file__).parent
cartan = run_path(str(source/"ch39-quantum-cartan-charge-floor.py"))
native, sectors, charges = cartan["native"], cartan["sectors"], cartan["charges"]


def full_blocks(height, basis):
    shell = native["shell"]
    ones = acb_mat([[1]*19 for _ in range(19)])
    green = (shell["laplacian"](0,height) + ones).inv() - ones/361
    roots = {}
    for a,b in combinations(charges,2):
        lap = shell["laplacian"](a-b, height)
        # 协变图拉普拉斯是磁边差的 Gram 矩阵。
        assert lap.det().real > 0
        roots[a-b] = lap.inv()
    return charge_blocks(height,basis,green,roots,sectors)


def charge_blocks(height, basis, green, roots, groups):
    shell = native["shell"]
    matrices = cartan["blocks"](height,green,basis,groups)
    modes = []
    for q in charges:
        frame = native["boundary_embedding"](shell["laplacian"](q,height))*basis
        for k in range(3):
            norm = sum(abs(frame[i,k])**2 for i in range(19)).sqrt()
            for i in range(19):
                frame[i,k] /= norm
        modes.append(frame)

    for a,b in combinations(range(3),2):
        remaining = 3-a-b
        g = roots[charges[a]-charges[b]]
        trace_terms = []
        for frame in (modes[a],modes[b]):
            trace_terms.append(acb_mat([[sum(g[i,i].real*frame[i,r].conjugate()*frame[i,c]
                                             for i in range(19)) for c in range(3)] for r in range(3)]))
        cross = acb_mat([[modes[a][i,r].conjugate()*modes[b][i,c]
                          for r,c in product(range(3),repeat=2)] for i in range(19)])
        # 后一因子行指标为原 a 颜色的列标，次指标为原 b 颜色的行标。
        exchange = cross.transpose()*g*cross.conjugate()
        for sector, matrix in zip(groups,matrices):
            for i,row in enumerate(sector):
                for j,col in enumerate(sector):
                    if row[remaining] != col[remaining]:
                        continue
                    value = -2*exchange[3*row[a]+col[b],3*col[a]+row[b]]
                    if row[a] == col[a]:
                        value += trace_terms[1][row[b],col[b]]
                    if row[b] == col[b]:
                        value += trace_terms[0][row[a],col[a]]
                    matrix[i,j] += value
    return matrices


def verify():
    import numpy as np
    ctx.prec = 160
    z = acb(-arb(1)/2,arb(3).sqrt()/2)
    basis = acb_mat([[z**(i*j) for j in range(3)] for i in range(3)])
    shell = native["shell"]
    _, rotation = run_path(str(source/"ch39-cyclic-two-characters-nine.py"))["characters"](shell["geo"]["sites"])
    run_path(str(source/"ch39-eleven-weak-eight-sites.py"))["check_cyclic_geometry"](shell,rotation)
    edge, = [z0 for i,j,dist,z0 in shell["geo"]["edges"] if (i,j,dist) == (0,2,32)]
    assert all(abs(1 - edge**(a-b)) > arb(".04") for a,b in combinations(charges,2))
    costs = {label:arb(0) for sector in sectors for label in sector}
    labels = []
    resolution = 2**30
    identity = acb_mat([[int(i == j) for j in range(9)] for i in range(9)])
    for n in range(2346312,2346345):
        matrices = full_blocks(acb.zeta_zero(n).imag, basis)
        bounds = []
        for section, matrix in zip(sectors,matrices):
            for i,label in enumerate(section):
                costs[label] += matrix[i,i].real/33
            seed = np.array([[complex(matrix[i,j]) for j in range(9)] for i in range(9)])
            center = int(np.linalg.eigvalsh(seed)[0]*resolution)
            lo, hi = arb(center-2)/resolution, arb(center+2)/resolution
            above = matrix - lo*identity
            below = matrix - hi*identity
            negative = False
            for k in range(1,10):
                def principal(a):
                    return acb_mat([[a[i,j] for j in range(k)] for i in range(k)]).det().real
                assert principal(above) > 0
                if principal(below) < 0:
                    negative = True
            assert negative
            bounds.append((lo,hi))
        winner = min(range(3),key=lambda k:bounds[k][1])
        assert all(bounds[winner][1] < bounds[k][0] for k in range(3) if k != winner)
        assert arb(".21618") < bounds[winner][0] < bounds[winner][1] < arb(".23123")
        labels.append(winner)
    best = costs.pop((2,2,2))
    assert arb(".34989") < best < arb(".34990") and all(x > arb(".35070") for x in costs.values())
    transitions = [2346312+j for j in range(32) if labels[j] != labels[j+1]]
    assert transitions == [2346321,2346323,2346324,2346333,2346334,2346336,2346338,2346340,2346343]
    print("整段平均的纯字符最低为 (2,2,2)，每枚零点的全轻空间基态能在 (.21618,.23123)。")
    print("相邻实际零点之间必有基态简并的左编号", transitions)


if __name__ == "__main__":
    verify()
