"""原格单胞十六个平移顶点的线丛行列式，严格有限地址与单进程 Schur 浮点探查。"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
closed = run_path(str(ROOT/"ch39-closed-five-link-three-clock38.py"))
source = closed["prior"]["search"]
CORNERS = tuple(product(range(2),repeat=4))
N, STEPS, shift = closed["N"], closed["STEPS"], closed["shift"]
ORIGIN = (0,0,0,0)


def corner_addresses(edges):
    total = defaultdict(lambda: [0,0])
    for (x,j), (p,q) in edges.items():
        for c in CORNERS:
            start = tuple((v-t) % N for v,t in zip(x,c))
            a = total[start,j]
            a[0] += p
            a[1] += q
    return {k:tuple(v) for k,v in total.items() if any(v)}


def loop_address(edges, x, j, k):
    xj, xk = shift(x,STEPS[j]), shift(x,STEPS[k])
    terms = (edges.get((x,j),(0,0)), edges.get((xj,k),(0,0)),
             edges.get((xk,j),(0,0)), edges.get((x,k),(0,0)))
    return tuple(a+b-c-d for a,b,c,d in zip(*terms))


def geometry(original):
    occupied = corner_addresses(original)
    for x in product(range(N),repeat=4):
        y = x
        p,q = 0,0
        for j in range(4):
            a,b = occupied.get((y,j),(0,0))
            p,q = p+a,q+b
            y = shift(y,STEPS[j])
        assert occupied.get((y,4),(0,0)) == (-p,-q)
    sites = sorted({y for x,j in occupied for y in (x,shift(x,STEPS[j]))})
    same_site = {key:(16*p,16*q) for key,(p,q) in original.items()}
    mismatch = [sum(occupied.get((x,i),(0,0)) != same_site.get((x,i),(0,0))
                    for x in product(range(N),repeat=4)) for i in range(5)]
    print("逐方向非零地址",[sum(j==i for _,j in occupied) for i in range(5)],
          "支持站数",len(sites),"同站十六次幂与角点乘积的地址不同边数",mismatch,flush=True)
    assert len(sites)==707 and mismatch == [256,256,225,225,420]
    for x,j,k,expected in (((0,2,1,12),1,2,(1,0)), ((2,12,0,1),0,3,(0,1))):
        local = loop_address(same_site,x,j,k)
        spatial = loop_address(occupied,x,j,k)
        delta = tuple(a-b for a,b in zip(spatial,local))
        assert delta == expected
        print("生成完整角地址格的方形",x,(j+1,k+1),"单胞减同站",delta)
    for x in (ORIGIN,(12,0,0,0),(2,0,0,0)):
        print(x,"12方形本地与单胞地址", loop_address(same_site,x,0,1),
              loop_address(occupied,x,0,1),flush=True)
    return occupied,sites


def floating_schur(green,sites):
    # 逐站装块，只存一个自由压缩矩阵，避免构造 (站数,站数,4) 的位置差数组。
    coordinates = np.array(sites)
    n = 4*len(sites)
    g = np.empty((n,n),dtype=complex,order="F")
    for i,x in enumerate(coordinates):
        delta = (x-coordinates).T
        g[4*i:4*i+4,:] = green[tuple(delta)].transpose(1,0,2).reshape(4,n)
    base = np.linalg.inv(g)
    del g
    return (base+base.conj().T)/2


def verify():
    ctx.prec = 128
    original,_ = closed["paths"]()
    occupied,sites = geometry(original)
    witness = (12,0,0,0)
    local = tuple(16*v for v in loop_address(original,witness,0,1))
    spatial = loop_address(occupied,witness,0,1)
    assert local != spatial
    green,coeff = source["free_model"]()
    base = floating_schur(green,sites)
    del green
    free = np.linalg.eigvalsh(base)
    nominal = base.shape[0]//2
    assert np.count_nonzero(free<0) == nominal
    print("自由Schur维数、数值距零",len(free),min(abs(free)),flush=True)
    off = {s:4*i for i,s in enumerate(sites)}
    for index in (48067,48068):
        a,b = source["clocks"](index)
        a,b = [acb(0,v).exp().arg() for v in (a,b)]
        witness_phase = acb(0,(spatial[0]-local[0])*a+(spatial[1]-local[1])*b).exp()
        assert not witness_phase.contains(1)
        h = base.copy(order="F")
        for (x,j),(p,q) in occupied.items():
            row,col = off[x],off[shift(x,STEPS[j])]
            change = coeff[j]*(np.exp(1j*(p*float(a)+q*float(b)))-1)
            h[row:row+4,col:col+4] += change
            h[col:col+4,row:row+4] += change.conj().T
        spectrum = np.linalg.eigvalsh(h)
        del h
        count = int(np.count_nonzero(spectrum<0))
        print(index,"回路差距",abs(witness_phase-1).str(12),"浮点Schur负正惯性",
              count,len(spectrum)-count,"推算净指数",count-nominal,
              "最近负、正本征值",spectrum[count-1],spectrum[count],flush=True)


if __name__ == "__main__":
    verify()
