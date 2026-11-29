"""认证整个耦合窗的运行有界，并复核匹配行列式的非零见证。"""

from pathlib import Path
from runpy import run_path

from flint import arb

ordered = run_path(str(Path(__file__).with_name("ch39-shell-ordered-thresholds.py")))
model = ordered["model"]
flow = model["model"]["flow"]
rg = flow["rg"]


def uniform_running():
    prefix = flow["prefix_time"]
    duration = flow["prior"]["tau"]-prefix
    loop = rg["loop"]
    initial_slopes = [2*b/loop for b in rg["beta"]]
    matrices, _ = flow["advance"](flow["initial"](), prefix, rg["G0"], initial_slopes)
    lower = []
    for start, slope, b, d in zip(rg["G0"], initial_slopes, rg["beta"], rg["d"]):
        at_prefix = start-prefix*slope
        worst_slope = 2*(b+9*d+arb(16)/3)/loop
        assert d >= 0
        lower.append(min(start, at_prefix, at_prefix-duration*max(arb(0), worst_slope)))
    assert all(x > arb(".89") for x in lower)
    assert all(c >= 0 for row in rg["C"] for c in row)
    # Hermitian 矩阵的最大行和控制其算子范数。
    size = max(sum(abs(h[i, j]) for j in range(3)).upper() for h in matrices for i in range(3))
    assert size < arb(".245")
    # 正矩阵流的最大本征值满足上 Dini 导数不等式 u' ≤ 45 u² / loop。
    denominator = 1-45*size*duration/loop
    assert denominator > 0
    bound = size/denominator
    assert bound < arb(".335")
    print("三种规范逆平方耦合在全部分段的共同下界", min(lower))
    print("公共前缀终点与后续全程的汤川平方矩阵范数上界", size, bound, flush=True)


if __name__ == "__main__":
    ordered["verify"]()
    uniform_running()
    model["verify"]()
