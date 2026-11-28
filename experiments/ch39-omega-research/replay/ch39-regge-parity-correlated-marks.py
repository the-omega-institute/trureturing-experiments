"""五种二余类标记在十条纯时间动量线的非零频率上严格消去角亏方差。"""
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path

import sympy as sp

from flint import arb


def verify():
    patterns = [v for v in product(range(2),repeat=5) if sum(v)%2==0 and any(v)]
    normal_parities = {tuple(int(k in pair) for k in range(5)) for pair in combinations(range(5),2)}
    hidden = [v for v in patterns if v not in normal_parities]
    assert len(normal_parities)==10 and len(hidden)==5 and all(sum(v)==4 for v in hidden)
    # 在最小偶周期的十六个平移胞上直接作离散特征标求和；
    # 偶周期大格中的二阶特征标均由此商格拉回。
    cells = list(product(range(2),repeat=4))
    def sign(k,cell):
        return (-1)**sum(a*b for a,b in zip(k[:4],cell))
    for chosen in hidden:
        for k in patterns:
            amplitude = sum(sign(k,cell)*sign(chosen,cell) for cell in cells)
            assert amplitude == (16 if k==chosen else 0)
    for k in normal_parities:
        assert sum(sign(k,cell) for cell in cells)==0
    # 同面型的两个独立 Bernoulli 标签可以取原来任一类的面积作为边缘均值。
    for a in (4-2*arb(3).sqrt(),2*arb(3).sqrt()-3):
        var=a*(1-a)
        energy=[arb(0),arb(0)]
        for b0,b1 in product(range(2),repeat=2):
            probability=prod(a if b else 1-a for b in (b0,b1))
            energy[0]+=probability*(arb(b0+b1)/2-a)**2
            energy[1]+=probability*(arb(b0-b1)/2)**2
        assert all((v-var/2).contains(0) for v in energy)
    raw = run_path(str(Path(__file__).with_name("ch39-regge-bernoulli-static-pole.py")))
    stars,weights = raw["deficit_rows"](level_fn=int.bit_count)
    # 横向角点 k=(pi,pi,pi,pi)，以原始平方边长掩码 3 检查实际角亏响应。
    power = sum(weights[f]*abs(sum(v*sp.I**e for (b,e),v in row.items() if b==2))**2
                for f,row in stars.items())
    assert power==42
    print("四支撑横向角点的原始角亏方差条目 W33",power)
    print("十五个非零二阶特征标，十个时间奇偶与五个四支撑奇偶互斥；常数与交错项各半方差")


if __name__=="__main__":
    verify()
