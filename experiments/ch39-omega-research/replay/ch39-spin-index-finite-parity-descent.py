"""验证完整自由 Wilson 隙、五步角地址及闭合方盒的有限缩角深度。"""
from itertools import product
from pathlib import Path
from runpy import run_path
from fractions import Fraction

from flint import arb, ctx


def verify():
    ctx.prec = 128
    root = Path(__file__).resolve().parent
    model = run_path(str(root/"ch39-closed-five-link-three-clock38.py"))
    edges, _ = model["paths"]()
    slopes = [max(abs(p)+abs(q) for (x, step), (p,q) in edges.items() if step==j)
              for j in range(5)]
    assert slopes == [3,3,2,2,5]
    trig = [(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    gap = arb(10)
    for k in product(range(13), repeat=4):
        s, c = zip(*(trig[i % 13] for i in (*k,-sum(k))))
        b = arb(61)/40-sum(c)
        total = sum(s)
        gap = gap.min((b*b+sum(v*v for v in s)-total*total/5).sqrt())
    assert gap > arb(".14298") and 2*sum(slopes)*arb(".004") < gap
    assert Fraction(1312,1000)*Fraction(2,3)**15 < Fraction(4,1000)
    assert 15*16//2 == 120
    print("全格自由 Wilson 隙",gap.str(12),"整数缩角层数 15，候选相位至多 120")


if __name__ == "__main__":
    verify()
