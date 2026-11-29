"""原十九站混合电场作用的 Gauss 解与三色轻输运行列式总相位。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import acb, arb, ctx

native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))


def verify():
    ctx.prec = 160
    shell = native["shell"]
    geo = shell["geo"]
    clocks = geo["phases"].__globals__
    pole = shell["soft"]["pole"]
    incidence = sp.zeros(len(geo["edges"]), 19)
    clock_edges = sp.zeros(incidence.rows, 2)
    neighbors = set()
    for k, (i,j,length,_) in enumerate(geo["edges"]):
        incidence[k,i], incidence[k,j] = 1, -1
        if pole in (i,j):
            neighbors.update((i,j))
        elif length in (724,804):
            clock_edges[k,int(length == 804)] = 1
    assert len(neighbors) == 19
    pattern = [-255]*6 + [382]*3 + [30]*2 + [68]*2 + [30,0,30,30,30,68]
    v = sp.Matrix(pattern)/3629
    assert sum(v) == 0
    for k in (0,1):
        assert incidence.T*(incidence*v + clock_edges[:,k]) == sp.zeros(19,1)
    effective = clock_edges.T*(clock_edges + incidence*v*sp.ones(1,2))
    assert 3629*effective == sp.Matrix([[17952,-3822],[-3822,17952]])
    phi = [arb(x)*(clocks["a"]+clocks["b"])/3629 for x in pattern]
    assert sum(x**2 for x in phi).sqrt() < 1
    first, last = [acb.zeta_zero(i).imag for i in (2346312, 2346344)]
    assert first > 10**6 and shell["soft"]["point"]["study"]["offset"] > 0
    assert len(shell["soft"]["star"]["orbit"]) == 3
    delta = arb(23)/25*arb(2)**-20/first**2
    assert delta < arb("1e-18")
    count = 4096
    step = (last-first)/count
    second = (8*arb("11.2")**2/9 + 2*arb("44.53")/3)*sum(abs(x) for x in phi)
    angle = arb(0)
    for q in (-9,4,5):
        accum = arb(0)
        for j in range(count):
            h = first + (j+arb(1)/2)*step
            frame = native["boundary_embedding"](shell["laplacian"](q,h))
            adj = frame.conjugate().transpose()
            projection = frame*(adj*frame).solve(adj)
            accum += sum(phi[i]*projection[i,i].real for i in range(19))
        error = second*(last-first)**3/(24*count**2) + 15*arb("1e-18")*(last-first)
        angle -= q*(accum*step + arb(0,error.upper()))
    assert arb("1.215") < angle < arb("1.254")
    print("九维相对行列式的连续相位", angle.lower().str(12), angle.upper().str(12))


if __name__ == "__main__":
    verify()
