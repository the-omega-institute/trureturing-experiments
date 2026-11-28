"""用原图邻接数据核验任意酉边输运下三边界零模的锐稳定常数。"""
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mat

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def verify():
    boundary = set(graph["boundary_sites"]())
    interior = sorted(set(range(19)) - boundary)
    geom, soft = graph["geo"], graph["soft"]
    pole, tuned = soft["pole"], set(soft["star"]["orbit"])
    plus = {pole, *[i for i in interior if i != pole][:7]}
    assert len(plus) == 8 and len(interior) == 16 and not (tuned & boundary)
    cross = {(u,v) for u,v,_,_ in geom["edges"] if (u in boundary) != (v in boundary)}
    assert len(cross) == 48
    for i in interior:
        assert all(tuple(sorted((i,b))) in cross for b in boundary)
    lap = fmpq_mat(19,19)
    for i,j,_,_ in geom["edges"]:
        weight = fmpq(19,20) if pole in (i,j) and bool(tuned & {i,j}) else 1
        phase = 1
        if (i,j) in cross:
            phase = 1 if (i in plus or j in plus) else -1
        lap[i,i] += weight
        lap[j,j] += weight
        lap[i,j] = lap[j,i] = -weight*phase
    d = fmpq_mat([[lap[i,j] for j in range(19)] for i in interior])
    ones = fmpq_mat([[1] for _ in interior])
    assert d*d.transpose()*ones == 9*ones
    assert d.rank() == 16
    changed = fmpq_mat(d)
    for j,i in enumerate(interior):
        changed[j,i] -= 3
    assert changed.transpose()*ones == fmpq_mat(19,1)
    assert changed.rank() == 15
    print("未削弱的边界连边、达到的非零奇异值、临界前后左右核维数",
          len(cross), 3, (19-d.rank(),16-d.rank()), (19-changed.rank(),16-changed.rank()))


if __name__ == "__main__":
    verify()
