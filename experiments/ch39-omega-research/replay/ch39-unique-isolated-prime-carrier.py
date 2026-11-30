"""在原壳所有点对的同一线性移频窗中，检验哪个素数幂载频能单独读出自身。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
shell = run_path(str(here/"ch39-arc-relative-determinant.py"))
prime = run_path(str(here/"ch39-smoothed-prime-unification.py"))


def verify():
    ctx.prec = 128
    lengths = sorted({sum((a-b)**2 for a,b in zip(p,q))
                      for p,q in combinations(shell["sites"],2)})
    shifts = [arb(5)*shell["theta"](d)/19 for d in lengths]
    width = arb(1)/32
    assert len(shifts) == 30
    assert shifts[0]-width < 0 and shifts[-1]+width > (arb(3)/2).log()
    gap = max((b-a).upper() for a,b in zip(shifts,shifts[1:]))
    assert gap < arb(".035351") < 2*width
    # 对 n≥30 用 Nagura 素数区间定理；余下逐个找更小的算术原子。
    for n in range(3,30):
        if prime["prime_base"](n) is None:
            continue
        other = next(v for v in range(n-1,1,-1) if prime["prime_base"](v) is not None)
        assert 3*other >= 2*n
        assert any(abs((arb(n)/other).log()-s) < width for s in shifts)
    assert arb(2).log()+width < arb(3).log()
    assert arb(2).log()-shifts[-1] > width
    print("三十个失谐中心的最大相邻间隔",gap.str(12))
    print("严格覆盖的外端", (shifts[0]-width).str(12),(shifts[-1]+width).str(12))
    assert abs((arb(3)/2).log()-shifts[-1]) < width
    print("改以 3 为载频时，平方长",lengths[-1],"的真弦检出 2")


if __name__ == "__main__":
    verify()
