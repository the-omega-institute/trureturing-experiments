"""两实际高度共用量子信道的六站障碍与必须改变的信道距离。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))


def low_blocks(h,unit,cutoff):
    matrix = geometry["normalized"](37257,h,())/unit
    vals,V = matrix.eig(right=True,algorithm="rump")
    order = sorted(range(len(vals)),key=lambda j:vals[j].real.mid())
    assert all(v.imag.contains(0) and v.real>0 for v in vals)
    assert all(vals[i].real<vals[j].real for i,j in zip(order,order[1:]))
    assert 1/vals[order[9]].real<cutoff<1/vals[order[8]].real
    events = []
    for j in order[:9]:
        norm = sum(abs(V[i,j])**2 for i in range(len(vals)))
        v = acb_mat([[V[i,j]] for i in range(9)])
        block = v*v.conjugate().transpose()*(vals[j].real/norm)
        events.append((1/vals[j].real,block))
    return events


def adj(m):
    return m.conjugate().transpose()


def row_norm(m):
    return max(sum(abs(x) for x in row) for row in m.tolist())


def trace_norm(m,sites,lower):
    matrix = acb_mat([[m[i,j] for j in sites] for i in sites])
    n = len(sites)
    w,v = np.linalg.eigh(np.array(matrix.tolist(),dtype=complex))
    scale = 2**25
    vals = [arb(int(round(x*scale)))/scale for x in w]
    basis = acb_mat([[acb(int(round(x.real*scale)),int(round(x.imag*scale)))/scale
                      for x in row] for row in v])
    weights = acb_mat(n,n)
    for i,x in enumerate(vals):
        weights[i,i] = (1 if x>=0 else -1) if lower else x
    proposal = basis*weights*adj(basis)
    if lower:
        # ||V sign V*|| <= ||V*V||，用它构造迹范数的对偶见证。
        return (matrix*proposal).trace().real/row_norm(adj(basis)*basis)
    size = sum(abs(x)*sum(abs(basis[j,i])**2 for j in range(n)) for i,x in enumerate(vals))
    return size+n*row_norm(matrix-proposal)


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    ref = geometry["six"]["spectrum"](37257,35,())
    unit = (sum(x.log() for x in ref[:9])/9).exp()
    cutoff = arb(1)/10000
    assert 1/(ref[9]/unit)<cutoff
    events = low_blocks(36,unit,cutoff)
    events += [(t,-matrix) for t,matrix in low_blocks(39,unit,cutoff)]
    events.sort(key=lambda pair:pair[0].mid(),reverse=True)
    active = acb_mat(9,9)
    intervals = []
    for (end,change),next_end in zip(events,[p[0] for p in events[1:]]+[cutoff]):
        assert end>next_end
        active += change
        intervals.append((end-next_end,acb_mat(active)))
    def distance(sites,lower):
        return sum(w*trace_norm(m,sites,lower) for w,m in intervals)/4
    all_nine = distance(range(9),True)
    six = distance((0,1,4,6,7,8),True)
    five = max(distance(s,False).upper() for s in combinations(range(9),5))
    assert all_nine>arb("1.58632") and six>arb("1.03131") and five<arb(".79221")
    change = 4*(all_nine-1)/9
    assert change>arb(".26058")
    print("九站、指定六站的距离下界、所有五站的最大上界",all_nine.str(11),six.str(11),five.str(11))
    print("单位逐模预算迫使两信道的钻石距离至少在一处超过",change.str(10))


if __name__=="__main__":
    verify()
