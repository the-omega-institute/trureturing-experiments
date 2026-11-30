"""同一个最短弧桥与两条原钟链的四边环，经一次与二次观测读取的素数幂。"""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
band = run_path(str(here / "ch39-sixth-shortest-arc-readout.py"))
shell = run_path(str(here / "ch39-arc-relative-determinant.py"))
table = run_path(str(here / "ch39-prime-two-integer-input.py"))


def characters():
    # 指数 (i,j) 代表 exp(2it(iw+jf))。
    loop = {(0, 0): Fraction(1, 2)}
    for sign in (-1, 1):
        loop[sign, 0] = loop[0, sign] = Fraction(1, 4)
    for signs in product((-1, 1), repeat=2):
        loop[signs] = Fraction(-1, 8)
    square = defaultdict(Fraction)
    for (i, j), c in loop.items():
        for (k, l), d in loop.items():
            square[i+k, j+l] += c*d
    assert square[0, 0] == Fraction(9, 16)
    return loop, square


def certified_heights(cutoff):
    values = (here / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(values).hexdigest() == table["digest"]
    count = band["window"]["count_zeros"](cutoff)
    heights = [(arb(int.from_bytes(values[12*k:12*k+12], "big")) + arb(0, arb(1)/2)) / 2**80
               for k in range(count+1)]
    assert 0 < heights[0] and heights[-2] < cutoff < heights[-1]
    return heights[:-1]


def verify():
    ctx.prec = 160
    cutoff = 4000
    heights = certified_heights(cutoff)
    f = 6*shell["theta"](12)
    tail = band["tail"](cutoff, arb(5))
    totals = {}
    for chord, w in ((724, shell["a"]), (804, shell["b"])):
        cos_loop = [(2*(t/384).sinc()**12, 1-2*(t*w).sin()**2*(t*f).sin()**2) for t in heights]
        for degree, poly in enumerate(characters(), 1):
            contributions = defaultdict(lambda: arb(0))
            baseline, linear = arb(0), arb(0)
            weight = Fraction(0)
            for (i, j), coefficient in poly.items():
                if (i, j) <= (0, 0):
                    continue
                assert coefficient == poly[-i, -j]
                v = 2*abs(i*w+j*f)
                assert arb(1)/32 < v < 5
                c = arb(2*coefficient.numerator)/coefficient.denominator
                weight += 2*abs(coefficient)
                baseline += c*band["window"]["nonprime"](v)
                linear += c*(v/2).exp()*band["window"]["hyperbolic_window"](arb(1)/2)
                for n, (delta, _) in band["prime"]["prime_band"](v).items():
                    p = band["prime"]["prime_base"](n)
                    contributions[n] += c*arb(p).log()/arb(n).sqrt()*band["finite"]["density"](delta, 12)
            constant = poly[0, 0]
            centered = arb(constant.numerator)/constant.denominator
            observed = baseline - sum(k*(value**degree-centered) for k, value in cos_loop)
            prime = sum(contributions.values())
            error = (arb(weight.numerator)/weight.denominator)*tail
            assert abs(observed-prime) < error < arb("1e-8")
            expected = {4} if degree==1 else ({4, 17, 89} if chord==724 else {4, 17, 27, 43, 107, 109, 113})
            assert set(contributions) == expected
            totals[chord, degree] = prime, observed, linear
            print(chord, degree, "带内素数幂与总读数、有限零点、线性主项",
                  sorted(contributions), prime.str(14), observed.str(14), linear.str(14))
            if chord == 804 and degree == 2:
                assert arb("-5.402") < contributions[43] < arb("-5.401")
                assert prime < 0 < prime-contributions[43]
    a, b = totals[724,1][0], totals[804,1][0]
    assert abs(a-b) < arb("1e-40") and arb("4.91568e-7") < a < arb("4.91569e-7")
    assert arb("3.07496") < totals[724,2][1] < arb("3.07498")
    assert arb("-1.78866") < totals[804,2][1] < arb("-1.78865")
    print("计入的实际正零点与单频临界带尾界", len(heights), tail.str(10))


if __name__ == "__main__":
    verify()
