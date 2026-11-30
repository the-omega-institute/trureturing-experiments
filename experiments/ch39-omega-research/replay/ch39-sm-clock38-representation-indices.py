"""同一第 38 枚方盒联络上五个标准模型表示的完整重叠指数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
closed = run_path(str(ROOT / "ch39-closed-five-link-three-clock38.py"))
# 场，整数超荷 6Y，弱权，颜色重数（共轭色也有三个独立副本）。
REPS = (("Q", 1, (1,-1), 3), ("L", -3, (1,-1), 1),
        ("u^c", -4, (0,), 3), ("d^c", 2, (0,), 3), ("e^c", 6, (0,), 1))


def verify():
    ctx.prec = 128
    edges, sites = closed["paths"]()
    base, error, coeff = closed["base_candidate"](sites)
    free, gap0 = closed["prior"]["inertia_gap"](base)
    assert free == [518, 518] and gap0 > error
    offset = {x: 4*i for i, x in enumerate(sites)}
    a, b = closed["prior"]["search"]["clocks"](38)
    assert [max(abs(p)+abs(q) for (x, j), (p, q) in edges.items() if j == k)
            for k in range(5)] == [3, 3, 2, 2, 5]
    width = arb(15)/100000
    indices = {0: 0}
    for power, expected in ((1, 3), (2, 2), (3, 0)):
        block = base*1
        for (x, j), (p, q) in edges.items():
            i = offset[x]
            l = offset[closed["shift"](x, closed["STEPS"][j])]
            hop = coeff[j]*(acb(0, power*(p*a+q*b)).exp()-1)
            for s,t in product(range(4), repeat=2):
                block[i+s,l+t] += hop[s,t]
                block[l+t,i+s] += hop[s,t].conjugate()
        counts, gap = closed["prior"]["inertia_gap"](block)
        indices[power] = counts[0]-free[0]
        assert gap-error > 30*power*width and indices[power] == expected
        print("线幂、负正惯性、完整指数、真实 Schur 谱隙下界",
              power, counts, indices[power], (gap-error).lower().str(12), flush=True)

    per_color = {}
    for name, charge, weights, colors in REPS:
        assert all((charge+s) % 2 == 0 for s in weights)
        powers = [(charge+s)//2 for s in weights]
        per_color[name] = sum(indices[abs(k)] for k in powers)
        print(name, "带号线幂", powers, "每色及全表示指数", per_color[name], colors*per_color[name])
    assert list(per_color.values()) == [3, 5, 2, 3, 0]
    assert per_color["L"]-per_color["Q"] == per_color["u^c"]
    print("全部线幂共同保持指数的双角半宽", width.str(5))


if __name__ == "__main__":
    verify()
