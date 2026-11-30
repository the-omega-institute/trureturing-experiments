"""在固定的十九站阈值上，比较一个真实零点和同一连续双钟族中的另一背景。"""
import csv
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
shell = run_path(str(ROOT/"ch39-arc-relative-determinant.py"))
geometry = run_path(str(ROOT/"ch39-first-ten-smooth-fermion-higgs-control.py"))
grid = geometry["grid"]
certificate = run_path(str(ROOT/"ch39-yukawa-source-holdout16-reveal.py"))["certificate"]
color_weight = run_path(str(ROOT/"ch39-first-nine-gw-yukawa-projection.py"))["weight"]

def matter(lo, hi, a, b, trig, modes, source):
    center,radius = grid["real"]((lo+hi)/2),grid["real"]((hi-lo)/2)
    hg,h,_,_,_ = grid["certify"](lo,hi,a,b,trig,modes)
    assert hg != "zero"
    f,fgap,_ = certificate(center,radius,modes,geometry["approximate_lowest"],source,8*(a+b))
    assert fgap > 0
    if h != f:
        return h,f,arb(0)
    box = grid["real"](lo).union(grid["real"](hi))
    weights = []
    for k in (h, tuple(-i % 13 for i in h)):
        color, magnitude, gap = color_weight(k, box, source)
        assert color > 0 and gap > 0
        weights.append(color * magnitude)
    assert weights[0].overlaps(weights[1])
    return h, f, (weights[0] + weights[1]) / 2


def matrix_at(t):
    return shell["matrix"](0, shell["phases"](t))


def determinant(t):
    value = matrix_at(t).det()
    assert value.imag.contains(0) and value.real > 0
    return value.real


def pivot(t):
    inverse = matrix_at(t).inv()[0,0]
    assert inverse.imag.contains(0) and inverse.real > 0
    return 1/inverse.real


def matching_interval(seed, target):
    left, right = Fraction(seed), Fraction(seed)+Fraction(1, 1000)
    def side(x):
        value = determinant(grid["real"](x))-target
        assert not value.contains(0)
        return 1 if value > 0 else -1
    direction = side(left)
    assert side(right) == -direction
    # 只用连续性与端点异号；允许小盒里有多个同读数解。
    for _ in range(110):
        mid = (left+right)/2
        if side(mid) == direction:
            left = mid
        else:
            right = mid
    assert side(left)*side(right) == -1
    return left, right


def verify():
    ctx.prec = 256
    data = (ROOT/"ch39-yukawa-strength-holdout16-results.tsv").read_bytes()
    assert sha256(data).hexdigest() == "ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    truth = {int(row["index"]):row for row in csv.DictReader(StringIO(data.decode()),delimiter="\t")}
    a,b = [shell[key] for key in ("a","b")]
    modes = [(k, (*k,-sum(k)%13)) for k in product(range(13), repeat=4)
             if k <= tuple(-j%13 for j in k)]
    assert len(modes) == 14281
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    source = geometry["scan"]["source"]
    data96 = (ROOT/"ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(data96).hexdigest() == "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    for n, seed in ((12177, "11706.942"), (12182, "11718.430")):
        row = truth[n]
        original = grid["real"](Fraction(row["height_lo"])).union(grid["real"](Fraction(row["height_hi"])))
        lo,hi = matching_interval(seed, determinant(original))
        whole = grid["real"](lo).union(grid["real"](hi))
        h,f,strength = matter(lo,hi,a,b,trig,modes,source)
        original_j = arb(row["J_lo"]).union(arb(row["J_hi"]))
        separation = pivot(whole)-pivot(original)
        if n == 12177:
            assert original_j > arb(".5828") and strength.is_zero() and separation > arb(".02149")
        else:
            assert original_j.is_zero() and strength > arb(".91299") and separation > arb(".0003592")
        print(n, "同阈值高度、希格斯与费米动量代表、强度、枢轴增量",
              whole.str(20), h, f, strength.str(13), separation.str(12), flush=True)
        other = 31739 if n == 12177 else 13819
        code = int.from_bytes(data96[12*(other-1):12*other],"big")
        lower = Fraction(2*code-1,2**81)
        upper = Fraction(2*code+1,2**81)
        height = grid["real"](lower).union(grid["real"](upper))
        h,f,j = matter(lower,upper,a,b,trig,modes,source)
        gap = (determinant(height)/determinant(original)).log()
        if n == 12177:
            assert arb("-.00001653") < gap < arb("-.00001651") and j.is_zero()
        else:
            assert arb("-.0000104") < gap < arb("-.00001036")
            assert arb(".9696") < j < arb(".9698")
        print(n,other,"两枚实际零点的对数阈值差、后一枚的强度及枢轴差",
              gap.str(12),j.str(12),(pivot(height)-pivot(original)).str(12),flush=True)


if __name__ == "__main__":
    verify()
