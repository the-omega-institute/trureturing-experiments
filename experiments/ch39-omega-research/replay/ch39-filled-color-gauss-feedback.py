"""九个轻态填满时，SU(3) 两个 Cartan 方向的电势反馈。"""
from pathlib import Path
from runpy import run_path
from flint import arb, arb_mat, acb, ctx
import sympy as sp

native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))


def verify():
    ctx.prec = 160
    shell = native["shell"]
    graph = sp.zeros(19)
    for i,j,_,_ in shell["geo"]["edges"]:
        graph[i,i] += 1
        graph[j,j] += 1
        graph[i,j] -= 1
        graph[j,i] -= 1
    # 在常数方向加 19，剩余本征值恰为非零图谱。
    pinned = graph + sp.ones(19)
    assert (pinned - 8*sp.eye(19)).is_positive_definite
    inverse = pinned.inv()
    green = arb_mat([[arb(int(x.p))/int(x.q) for x in inverse.row(i)] for i in range(19)])
    first, last = [acb.zeta_zero(i).imag for i in (2346312,2346344)]
    count = 4096
    step = (last-first)/count
    speed = arb(18).sqrt()*arb("11.2")/3
    acceleration = arb(57).sqrt()*(8*arb("11.2")**2/9+2*arb("44.53")/3)
    total = arb(0)
    error = arb(0)
    for j in range(count):
        height = first + (j+arb(1)/2)*step
        columns = []
        for q in (-9,4,5):
            frame = native["boundary_embedding"](shell["laplacian"](q,height))
            adj = frame.conjugate().transpose()
            projection = frame*(adj*frame).solve(adj)
            columns.append([projection[i,i].real for i in range(19)])
        rows = []
        for values in zip(*columns):
            mean = sum(values)/3
            rows.append([x-mean for x in values])
        source = arb_mat(rows)
        potential = green*source
        value = sum(x*y for x,y in zip(source.entries(),potential.entries()))
        total += value*step
        local_norm = sum(x**2 for x in source.entries()).sqrt()+speed*step/2
        second = (speed**2 + local_norm*acceleration)/4
        error += second*step**3/24
    # Lδ-L0 的范数至多 4δ，全段 δ<10^-18，三份占据的范数平方和不超过九。
    error += (last-first)*arb("1e-18")
    answer = total + arb(0,error.upper())
    assert arb(".00310") < answer < arb(".00493")
    assert arb(".00247") < answer/arb("1.254") and answer/arb("1.215") < arb(".00406")
    print("反馈相位系数下、上界", answer.lower().str(12), answer.upper().str(12))


if __name__ == "__main__":
    verify()
