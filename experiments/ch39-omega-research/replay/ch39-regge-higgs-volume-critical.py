"""四分量破缺标量与八层 Regge 格的体积阈值及临界端点证书。"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

import sympy as sp


def verify():
    source = run_path(str(Path(__file__).with_name("ch39-regge-conformal-mode.py")))
    anchored = source["vertex_coefficients"](source["symbol"]["coefficients"]())
    signs = F(0)
    homogeneous = F(0)
    for (i,j,offset), value in anchored.items():
        a = source["step"](i+1)
        b = source["step"](j+1)
        qa, qb = (F(sum(v)*(5-sum(v)),5) for v in (a,b))
        signs += F(value,240)*qa*qb*(1+(-1)**a[2])*(1+(-1)**b[2])*(-1)**(offset[2]%2)
        if i == j == 2:
            homogeneous += F(value,240)
    assert signs == F(48,5) and homogeneous == F(-2,5)

    # 每个非空正向坐标子集给一条边；在此周期商上不与逆边或其他子集重合。
    vertices = list(product(range(8),range(4),range(4),range(4)))
    edges = set()
    for h,b,c,d in vertices:
        for mask in range(1,16):
            step = source["step"](mask)
            turns, height = divmod(h+step[0]-step[1],8)
            target = (height, (b+step[1]+4*turns)%4, (c+step[2])%4,(d+step[3])%4)
            edges.add(tuple(sorted(((h,b,c,d), target))))
    n, m = len(vertices), len(edges)
    assert (n,m) == (512,7680)
    assert (m-2*n-1, m-4*n-1, (m-4*n)//2) == (6655,5631,2816)
    w, lam, density = sp.symbols("w lambda x", real=True)
    assert sp.expand(lam*(density+w/lam)**2/4 - w**2/(4*lam)
                     - (w*density/2+lam*density**2/4)) == 0
    print("两个曲率方向为 48/5 和 −2/5，临界径向积分至少如 a^5631，临界右侧配分函数至少如 ε^−2816。")


if __name__ == "__main__":
    verify()
