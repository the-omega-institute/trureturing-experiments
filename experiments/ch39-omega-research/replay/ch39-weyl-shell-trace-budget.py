"""完整外尔多重态使用同一壳代数时，统一迹比的最少规范重数与轨道数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb,arb_mat,ctx

ROOT = Path(__file__).resolve().parent
# Q,u^c,d^c,L,e^c 顺序。将 Y²、T_3²、单个色生成元的迹统一乘六。
TRACES = ((1,9,6),(8,0,3),(2,0,3),(3,3,0),(6,0,0))
FIVE = (0,0,1,1,0)
TEN = (1,1,0,0,1)
FAMILY = (1,1,1,1,1)


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def indices(packet):
    return tuple(sum(count*t[i] for count,t in zip(packet,TRACES,strict=True)) for i in range(3))


def balanced(packet):
    y,w,c = indices(packet)
    return w==c and 3*y==5*w


def fits_full(m):
    return [(a,(m-7*a)//6) for a in range(m//7+1) if (m-7*a)%6==0]


def verify():
    shell = load("shell-weak-extra-states")
    graph = load("three-ray-chiral-boundary")
    ctx.prec = 384
    rows = []
    for n in (2345698,2346180,2346228):
        weights = shell["weights"](graph,n)
        rows.append([sum(w for (sector,rank),w in weights.items() if sector==k) for k in range(3)])
    det = arb_mat(rows).det()
    assert arb("-25622045844")<det<arb("-25622045842")
    print("三零点扇区谱权行列式",det.str(12),flush=True)

    for packet in product(range(3),repeat=5):
        q,u,d,l,e = packet
        assert balanced(packet)==(q+l==u+d and u+e==2*q)
    assert balanced(FIVE) and balanced(TEN) and balanced(FAMILY)
    assert indices(FIVE)==(5,3,3) and indices(TEN)==(15,9,9)
    # 把每个非空扇区指派给该包中出现的 Q 或 d。两个桶的最优容量为 12。
    sizes = (7,6,6)
    cap = min(max(sum(d for d,i in zip(sizes,tag) if i==j) for j in (0,1))
              for tag in product((0,1),repeat=3))
    assert cap==12
    used = [7*a+6*b+6*c for a,b,c in zip(TEN,FIVE,FIVE,strict=True)]
    assert max(used)==12
    assert fits_full(12)==[(0,2)] and fits_full(13)==[(1,1)]
    for m in range(3,27,3):
        options = fits_full(m)
        assert all(a==0 for a,b in options) or all(b==0 for a,b in options)
    assert fits_full(27)==[(3,1)]
    split = []
    for plus in product((0,1),repeat=5):
        minus = tuple(1-x for x in plus)
        if balanced(plus) and balanced(minus) and plus[0]+plus[3]>0 and minus[0]+minus[3]>0:
            split.append((plus,minus))
    assert set(split)=={(FIVE,TEN),(TEN,FIVE)}
    print("可留零传播时最小重数，全部传播时首个重数，三代全传播的首个轨道数",cap,13,9)


if __name__=="__main__":
    verify()
