"""完整壳矩阵作单粒子跃迁，有限排斥下单占据投影的唯一满反对称态。"""
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))
U = 10**24


def hop(state, create, remove):
    if not state & (1<<remove) or state & (1<<create):
        return None
    left = (state & ((1<<remove)-1)).bit_count()
    state ^= 1<<remove
    right = (state & ((1<<create)-1)).bit_count()
    return state | (1<<create), (-1)**(left+right)


def verify_exchange():
    # 直接验两站二阶交换的费米号。每个非平凡二跳在同一边上往返。
    flavors = 3
    moves = [(j,j+flavors) for j in range(flavors)]
    moves += [(b,a) for a,b in moves]
    for a,b in product(range(flavors),repeat=2):
        state = (1<<a)|(1<<(b+flavors))
        swapped = (1<<b)|(1<<(a+flavors))
        result = {}
        for i,j in moves:
            first = hop(state,i,j)
            if first is None:
                continue
            for k,l in moves:
                last = hop(first[0],k,l)
                if last is not None:
                    result[last[0]] = result.get(last[0],0)+first[1]*last[1]
        expected = {} if a==b else {state:2,swapped:-2}
        assert {s:v for s,v in result.items() if v}==expected


def verify():
    verify_exchange()
    geom = cover["geometry"]
    geom["study"]["source"]["native"]["refresh_geometry"]()
    six = geom["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    bounds = []
    for scale,far in grids:
        H = geom["normalized"](scale,35,far)
        n = H.nrows()
        L = acb_mat(n,n)
        for i in range(n):
            for j in range(i):
                weight = abs(H[i,j])**2
                L[i,j] = L[j,i] = -weight
                L[i,i] += weight
                L[j,j] += weight
        assert geom["finite"]["negative_inertia"](L,[1]*n,12)==1
        tau = n*cover["row_bound"](H)+abs(H.trace())
        assert tau < 74_000_000
        # 单占据低簇在 [-tau,tau]。余项与能量导数估计对整个低簇一致。
        resolvent_distance = U-2*tau
        remainder = 2*tau**3/(U*resolvent_distance)
        lipschitz = (tau/resolvent_distance)**2
        gap = (arb(24)/U-2*remainder)/(1+lipschitz)
        assert gap > arb("2.23e-23") and lipschitz < arb("5.5e-33")
        excited = (comb(n*n,n)-1)*(-arb(12)*10**24*gap).exp()
        assert excited < arb("1e-20")
        bounds.append((gap,lipschitz,excited))
    print("十二张网格全相位的有限排斥谱隙下界、基态多占据概率上界、热激发概率上界",
          min(z[0] for z in bounds).str(12),max(z[1] for z in bounds).str(12),
          max(z[2] for z in bounds).str(12))


if __name__=="__main__":
    verify()
